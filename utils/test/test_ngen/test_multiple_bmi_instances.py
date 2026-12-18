"""Check sequential SUMMA cases and concurrent GRU updates through BMI."""

import argparse
import ctypes
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Barrier

from netCDF4 import Dataset

BMI_SUCCESS = 0
BMI_FAILURE = 1

LEADING_CATCHMENT = "cat-2863625"
TRAILING_CATCHMENT = "cat-2863819"
GAUGE_CATCHMENT = "cat-11223"

# Number of hourly updates per catchment in both serial and concurrent runs.
RUN_HOURS = 48

# Hours the leading model advances before the trailing model takes its first step.
HEAD_START_HOURS = 6


# Each catchment uses its bundled GRU configuration and hourly forcing.
def prepare_inputs(work, case, catchments, realization_file, forcing_file, first_hour):
    domain = Path(__file__).resolve().parent / case
    settings = domain / "settings"
    summa_settings = settings / "SUMMA"
    example_root = f"./extern/summa/summa/utils/test/test_ngen/{case}"
    example_settings = example_root + "/settings/SUMMA"
    case_dir = work / case
    case_dir.mkdir()
    manager = (summa_settings / "fileManager.txt").read_text()
    manager = manager.replace(example_root, str(domain))
    manager = manager.replace(str(domain / "simulations/run_1/SUMMA"), str(case_dir))
    file_manager = case_dir / "fileManager.txt"
    file_manager.write_text(manager)

    # Read each case's hourly forcing before starting threads.
    realization = json.loads((settings / realization_file).read_text())
    modules = realization["global"]["formulations"][0]["params"]["modules"]
    names = modules[0]["params"]["variables_names_map"]
    inputs = {}
    with Dataset(domain / "forcing" / forcing_file) as dataset:
        ids = list(dataset["ids"][:])
        for catchment in catchments:
            # All GRUs in a case share one file manager.
            config = case_dir / f"{catchment}.input"
            namelist = (settings / config.name).read_text()
            config.write_text(namelist.replace(
                example_settings + "/fileManager.txt", str(file_manager)
            ))

            row = ids.index(catchment)
            forcing = {
                name: dataset[var][row, first_hour:first_hour + RUN_HOURS]
                for name, var in names.items()
            }
            inputs[catchment] = (config, forcing)
    return inputs


# The Fortran BMI bridge expects paths and variable names in fixed-size buffers.
def bmi_string(text):
    return ctypes.create_string_buffer(str(text).encode(), 2048)


# A nonzero status raises a Python exception naming the failed BMI function.
def check_bmi_status(status, function, arguments):
    if status != BMI_SUCCESS:
        raise RuntimeError(f"{function.__name__} returned BMI status {status}")
    return status


# A registered instance still needs finalization after a rejected initialization.
def initialize(bmi, config, expected_status=BMI_SUCCESS):
    model = ctypes.c_void_p()
    bmi.register_bmi(ctypes.byref(model))
    status = bmi.initialize(ctypes.byref(model), bmi_string(config))
    if status != expected_status:
        bmi.finalize(ctypes.byref(model))
        raise AssertionError(
            f"initialize({config}) returned BMI status {status}, expected {expected_status}"
        )
    return model


# Supply one hourly forcing record before the model advances.
def set_forcing(bmi, model, forcing, hour):
    for name, series in forcing.items():
        value = ctypes.c_float(series[hour])
        bmi.set_value_float(
            ctypes.byref(model), bmi_string(name), ctypes.byref(value)
        )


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
    return {"time": time.value, "runoff": runoff.value}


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
    model = initialize(bmi, provo_config)
    try:
        # SUMMA must reject the gauge while Provo uses the shared model decisions
        # and parameter tables. Provo must still advance after the rejection.
        rejected = initialize(bmi, gauge_config, expected_status=BMI_FAILURE)
        bmi.finalize(ctypes.byref(rejected))
        advance_hours(bmi, model, provo_forcing, range(RUN_HOURS))
    finally:
        bmi.finalize(ctypes.byref(model))

    # Retry the same gauge configuration with a new instance. Each hourly model
    # time and runoff value must match the first gauge run exactly.
    results = run_serial(bmi, gauge_config, gauge_forcing)
    compare_results(GAUGE_CATCHMENT, results, reference)
    print(f"PASS: sequential cases matched the gauge reference for all {RUN_HOURS} hours")


# Two Provo GRUs share a file manager but advance at different model times.
# Compare each GRU's model time and runoff with its own serial run at every hour.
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
    # initialize checks its own status because one call is expected to fail.
    for function in (
        bmi.register_bmi, bmi.set_value_float,
        bmi.update, bmi.get_current_time, bmi.get_value_float,
        bmi.finalize,
    ):
        function.errcheck = check_bmi_status

    with TemporaryDirectory() as directory:
        work = Path(directory)
        # Both forcing files start at midnight. Provo starts at 01:00, the gauge at 00:00.
        provo = prepare_inputs(
            work, "domain_provo", (LEADING_CATCHMENT, TRAILING_CATCHMENT),
            "provo_realization_config_w_summa_bmi.json", "forcings.nc", first_hour=1,
        )
        gauge = prepare_inputs(
            work, "gauge_01073000", (GAUGE_CATCHMENT,),
            "example_realization_config_w_summa_bmi.json", "ngen_forcing_from_summa.nc",
            first_hour=0,
        )
        test_sequential_cases(bmi, provo, gauge)
        test_concurrent_instances(bmi, provo)
