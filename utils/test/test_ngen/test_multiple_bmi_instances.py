"""Check sequential SUMMA cases and concurrent GRU updates through BMI."""

import argparse
import ctypes
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Barrier

from bmi_test_utils import (
    BMI_FAILURE, bmi_string, check_bmi_status, initialize, prepare_inputs,
    prepare_provo_inputs, set_forcing,
)

LEADING_CATCHMENT = "cat-2863625"
TRAILING_CATCHMENT = "cat-2863819"
GAUGE_CATCHMENT = "cat-11223"

# Number of hourly updates per catchment in both serial and concurrent runs.
RUN_HOURS = 48

# Hours the leading model advances before the trailing model takes its first step.
HEAD_START_HOURS = 6


# Advance one time step and read its results.
def update_and_read(bmi, model):
    bmi.update(ctypes.byref(model))
    time = ctypes.c_double()
    runoff = ctypes.c_float()
    bmi.get_current_time(ctypes.byref(model), ctypes.byref(time))
    bmi.get_value_float(
        ctypes.byref(model), bmi_string("land_surface_water__runoff_volume_flux"),
        ctypes.byref(runoff),
    )
    # Preserve the BMI bit patterns, including the sign of zero.
    return {"time": bytes(time), "runoff": bytes(runoff)}


def advance_hours(bmi, model, forcing, hours):
    results = []
    for hour in hours:
        set_forcing(bmi, model, forcing, hour)
        results.append(update_and_read(bmi, model))
    return results


def run_serial(bmi, config, forcing):
    model = initialize(bmi, config)
    try:
        return advance_hours(bmi, model, forcing, range(RUN_HOURS))
    finally:
        bmi.finalize(ctypes.byref(model))


def compare_results(catchment, results, reference):
    for hour, expected in enumerate(reference):
        actual = results[hour]
        if actual != expected:
            raise AssertionError(
                f"{catchment}, hour {hour + 1}: expected {expected}, got {actual}"
            )


# Gauge 01073000 and Provo use different file managers. The host can switch
# cases in one process only after the last instance of the current case finalizes.
def test_sequential_cases(bmi, provo, gauge):
    # Record 48 hours of gauge results before loading any Provo settings.
    gauge_config, gauge_forcing = gauge[GAUGE_CATCHMENT]
    reference = run_serial(bmi, gauge_config, gauge_forcing)

    provo_config, provo_forcing = provo[LEADING_CATCHMENT]
    other_config, _ = provo[TRAILING_CATCHMENT]

    # If the gauge inherits Provo's statePath, it will open this empty file
    # instead of its own initial conditions in settingsPath.
    state_dir = provo_config.parent / "restarts"
    state_dir.mkdir()
    (state_dir / "coldstate_tiled_by_hru.nc").touch()
    with (provo_config.parent / "fileManager.txt").open("a") as manager:
        manager.write(f"\nstatePath            '{state_dir}/'\n")

    model = initialize(bmi, provo_config)
    try:
        # Both Provo instances use the same file manager. The gauge uses another.
        other_model = initialize(bmi, other_config)
        try:
            rejected = initialize(bmi, gauge_config, expected_status=BMI_FAILURE)
            bmi.finalize(ctypes.byref(rejected))
        finally:
            bmi.finalize(ctypes.byref(other_model))

        # Finalizing one GRU must leave the shared settings in use by the other.
        # The remaining GRU must still advance after the second rejection.
        rejected = initialize(bmi, gauge_config, expected_status=BMI_FAILURE)
        bmi.finalize(ctypes.byref(rejected))
        advance_hours(bmi, model, provo_forcing, range(RUN_HOURS))
    finally:
        bmi.finalize(ctypes.byref(model))

    # Retry the same gauge configuration with a new instance. Each hourly model
    # time and runoff value must match the first gauge run bit for bit.
    results = run_serial(bmi, gauge_config, gauge_forcing)
    compare_results(GAUGE_CATCHMENT, results, reference)
    print(f"PASS: sequential cases matched the gauge reference for all {RUN_HOURS} hours")


# Two Provo GRUs share a file manager but advance at different model times.
# Compare each GRU's hourly model time and runoff bit for bit with its serial run.
def test_concurrent_instances(bmi, inputs):
    references = {}
    for catchment, (config, forcing) in inputs.items():
        references[catchment] = run_serial(bmi, config, forcing)

    # Pause the leading GRU after six hours while initializing the trailing GRU.
    # The leading GRU must resume at hour 7 while the trailing GRU starts at hour 1.
    leading_config, leading_forcing = inputs[LEADING_CATCHMENT]
    trailing_config, trailing_forcing = inputs[TRAILING_CATCHMENT]
    leading_model = initialize(bmi, leading_config)
    leading_results = advance_hours(
        bmi, leading_model, leading_forcing, range(HEAD_START_HOURS)
    )
    trailing_model = initialize(bmi, trailing_config)
    catch_up_start = RUN_HOURS - HEAD_START_HOURS

    # Release both host threads together, then let each advance independently.
    # The worker runs hours 7 through 48 and the calling thread runs hours 1 through 42.
    barrier = Barrier(2)

    def start_together(operation, *args):
        barrier.wait()
        return operation(*args)

    with ThreadPoolExecutor(max_workers=1) as worker:
        leading = worker.submit(
            start_together, advance_hours, bmi, leading_model, leading_forcing,
            range(HEAD_START_HOURS, RUN_HOURS),
        )
        trailing_results = start_together(
            advance_hours, bmi, trailing_model, trailing_forcing, range(catch_up_start)
        )
        leading_results.extend(leading.result())

        # Release both threads again for finalization and the trailing GRU's
        # hour 43 update. The calls may overlap, depending on thread scheduling.
        set_forcing(bmi, trailing_model, trailing_forcing, catch_up_start)
        closing = worker.submit(start_together, bmi.finalize, ctypes.byref(leading_model))
        trailing_results.append(start_together(update_and_read, bmi, trailing_model))
        closing.result()

    # closing.result() guarantees that hours 44 through 48 run after the leading GRU
    # finalizes. The trailing GRU still needs the shared snow and ice tables.
    trailing_results.extend(
        advance_hours(bmi, trailing_model, trailing_forcing,
                      range(catch_up_start + 1, RUN_HOURS))
    )
    bmi.finalize(ctypes.byref(trailing_model))

    compare_results(LEADING_CATCHMENT, leading_results, references[LEADING_CATCHMENT])
    compare_results(TRAILING_CATCHMENT, trailing_results, references[TRAILING_CATCHMENT])
    print(f"PASS: concurrent GRUs matched their serial references for all {RUN_HOURS} hours")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, help="OpenMP-enabled SUMMA BMI library")
    args = parser.parse_args()

    bmi = ctypes.CDLL(str(args.library.resolve()))
    # initialize checks its own status because two calls are expected to fail.
    for function in (
        bmi.register_bmi, bmi.set_value_float,
        bmi.update, bmi.get_current_time, bmi.get_value_float,
        bmi.finalize,
    ):
        function.errcheck = check_bmi_status

    with TemporaryDirectory() as directory:
        work = Path(directory)
        provo = prepare_provo_inputs(
            work, (LEADING_CATCHMENT, TRAILING_CATCHMENT), hours=RUN_HOURS,
        )
        # The gauge starts at midnight with the first forcing record.
        gauge = prepare_inputs(
            work, "gauge_01073000", (GAUGE_CATCHMENT,),
            "example_realization_config_w_summa_bmi.json", "ngen_forcing_from_summa.nc",
            first_hour=0, hours=RUN_HOURS,
        )
        test_sequential_cases(bmi, provo, gauge)
        test_concurrent_instances(bmi, provo)
