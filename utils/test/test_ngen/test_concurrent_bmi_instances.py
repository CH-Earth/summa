"""Compare two concurrent SUMMA BMI model instances with a single-instance run."""

import argparse
import ctypes
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Barrier

from netCDF4 import Dataset

DOMAIN = Path(__file__).resolve().parent / "domain_provo"
CATCHMENT = "cat-2863625"

# Number of hourly updates in the reference run and in each concurrent run.
RUN_HOURS = 48

# Hours the leading model advances before the trailing model takes its first step.
HEAD_START_HOURS = 6


# Both runs use the same Provo GRU configuration and hourly forcing.
def prepare_inputs(work):
    # The bundled namelist selects one GRU. Adapt its NextGen checkout paths in a
    # temporary directory so the same files work when SUMMA is the only checkout.
    settings = DOMAIN / "settings"
    example_root = "./extern/summa/summa/utils/test/test_ngen/domain_provo"
    manager = (settings / "SUMMA/fileManager.txt").read_text()
    manager = manager.replace(example_root + "/simulations/run_1/SUMMA", str(work))
    (work / "fileManager.txt").write_text(manager.replace(example_root, str(DOMAIN)))
    config = work / "bmi.input"
    namelist = (settings / f"{CATCHMENT}.input").read_text()
    config.write_text(namelist.replace(example_root + "/settings/SUMMA", str(work)))

    # Reuse the example's mapping from BMI names to forcing variables. Read the
    # hourly series before starting threads; the first model step is at 01:00,
    # one hour after the start of the bundled forcing file.
    realization_file = settings / "provo_realization_config_w_summa_bmi.json"
    realization = json.loads(realization_file.read_text())
    modules = realization["global"]["formulations"][0]["params"]["modules"]
    names = modules[0]["params"]["variables_names_map"]
    with Dataset(DOMAIN / "forcing/forcings.nc") as dataset:
        row = list(dataset["ids"][:]).index(CATCHMENT)
        forcing = {name: dataset[var][row, 1:RUN_HOURS + 1] for name, var in names.items()}
    return config, forcing


# The Fortran BMI bridge expects paths and variable names in fixed-size buffers.
def bmi_string(text):
    return ctypes.create_string_buffer(str(text).encode(), 2048)


# A nonzero status raises a Python exception naming the failed BMI function.
def check_bmi_status(status, function, arguments):
    if status != 0:
        raise RuntimeError(f"{function.__name__} returned BMI status {status}")
    return status


# The returned pointer identifies the initialized BMI model instance in subsequent calls.
def initialize(bmi, config):
    model = ctypes.c_void_p()
    bmi.register_bmi(ctypes.byref(model))
    bmi.initialize(ctypes.byref(model), bmi_string(config))
    return model


# Each hourly update uses its own forcing record and returns model time and runoff.
def advance_one_hour(bmi, model, forcing, hour):
    for name, series in forcing.items():
        value = ctypes.c_float(series[hour])
        bmi.set_value_float(
            ctypes.byref(model), bmi_string(name), ctypes.byref(value)
        )
    bmi.update(ctypes.byref(model))

    time = ctypes.c_double()
    runoff = ctypes.c_float()
    bmi.get_current_time(ctypes.byref(model), ctypes.byref(time))
    bmi.get_value_float(
        ctypes.byref(model), bmi_string("land_surface_water__runoff_volume_flux"),
        ctypes.byref(runoff),
    )
    return {"time": time.value, "runoff": runoff.value}


# The two concurrent runs are compared with a single-instance reference run.
def run(bmi, config, forcing):
    # A single BMI model instance supplies the expected time and runoff at each hour.
    reference_model = initialize(bmi, config)
    reference_results = [
        advance_one_hour(bmi, reference_model, forcing, hour)
        for hour in range(RUN_HOURS)
    ]
    bmi.finalize(ctypes.byref(reference_model))

    # Both BMI model instances start from the same inputs. Advancing the leading
    # model first gives the workers different forcing records and model times.
    leading_model = initialize(bmi, config)
    trailing_model = initialize(bmi, config)
    leading_results = [
        advance_one_hour(bmi, leading_model, forcing, hour)
        for hour in range(HEAD_START_HOURS)
    ]

    # Both host threads call the same library, each with its own BMI model pointer.
    # ctypes releases the Python interpreter lock while SUMMA executes each call.
    start_barrier = Barrier(2)

    # Each worker waits for the other to be ready, then advances its assigned model hours.
    def advance_hours(model, hours):
        start_barrier.wait()
        return [advance_one_hour(bmi, model, forcing, hour) for hour in hours]

    # Run the leading and trailing models concurrently in separate threads; the leading
    # model starts HEAD_START_HOURS ahead of the trailing model, but both take the same
    # number of steps.
    with ThreadPoolExecutor(max_workers=2) as workers:
        leading_future = workers.submit(
            advance_hours, leading_model, range(HEAD_START_HOURS, RUN_HOURS)
        )
        trailing_future = workers.submit(
            advance_hours, trailing_model, range(RUN_HOURS - HEAD_START_HOURS)
        )
        leading_results.extend(leading_future.result())
        trailing_results = trailing_future.result()

    # The trailing model must match the reference after the leading model finalizes.
    bmi.finalize(ctypes.byref(leading_model))

    # After finalizing the leading model, continue advancing the trailing model to catch up,
    # and then finalize it.
    for hour in range(RUN_HOURS - HEAD_START_HOURS, RUN_HOURS):
        trailing_results.append(advance_one_hour(bmi, trailing_model, forcing, hour))
    bmi.finalize(ctypes.byref(trailing_model))

    # Check that both the leading and trailing models match the reference
    for name, results in [("leading", leading_results), ("trailing", trailing_results)]:
        for hour in range(RUN_HOURS):
            for variable, wanted in reference_results[hour].items():
                actual = results[hour][variable]
                # Check bit-for-bit equality with the reference; concurrency should not
                # affect results.
                if actual != wanted:
                    raise AssertionError(
                        f"{name} BMI model, hour {hour + 1}, {variable}: "
                        f"expected {wanted}, got {actual}"
                    )
    print(f"PASS: both BMI model instances matched the reference for all {RUN_HOURS} hours")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, help="OpenMP-enabled SUMMA BMI library")
    args = parser.parse_args()

    bmi = ctypes.CDLL(str(args.library.resolve()))
    # ctypes checks the returned status after each of these BMI calls.
    for function in (
        bmi.register_bmi, bmi.initialize, bmi.set_value_float,
        bmi.update, bmi.get_current_time, bmi.get_value_float,
        bmi.finalize,
    ):
        function.errcheck = check_bmi_status

    with TemporaryDirectory() as directory:
        config, forcing = prepare_inputs(Path(directory))
        run(bmi, config, forcing)
