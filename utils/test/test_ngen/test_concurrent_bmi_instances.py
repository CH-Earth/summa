"""Compare two concurrent Provo catchments with their respective single-instance runs."""

import argparse
import ctypes
import json
import re
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Barrier

from netCDF4 import Dataset

DOMAIN = Path(__file__).resolve().parent / "domain_provo"
LEADING_CATCHMENT = "cat-2863625"
TRAILING_CATCHMENT = "cat-2863819"

# Number of hourly updates per catchment in both serial and concurrent runs.
RUN_HOURS = 48

# Hours the leading model advances before the trailing model takes its first step.
HEAD_START_HOURS = 6


# Each catchment uses its bundled GRU configuration and hourly forcing.
def prepare_inputs(work):
    settings = DOMAIN / "settings"
    summa_settings = settings / "SUMMA"
    example_root = "./extern/summa/summa/utils/test/test_ngen/domain_provo"
    example_settings = example_root + "/settings/SUMMA"
    example_output = example_root + "/simulations/run_1/SUMMA"
    manager_template = (summa_settings / "fileManager.txt").read_text()

    # Reuse the example's mapping from BMI names to forcing variables. Read the
    # hourly series before starting threads; the first model step is at 01:00,
    # one hour after the start of the bundled forcing file.
    realization_file = settings / "provo_realization_config_w_summa_bmi.json"
    realization = json.loads(realization_file.read_text())
    modules = realization["global"]["formulations"][0]["params"]["modules"]
    names = modules[0]["params"]["variables_names_map"]
    inputs = {}
    with Dataset(DOMAIN / "forcing/forcings.nc") as dataset:
        ids = list(dataset["ids"][:])
        # We make the different catchments use different routing decisions.
        # If an instance picks up the other catchment's routing decision,
        # its runoff can differ from its own serial reference and cause the test to fail.
        for catchment, routing in (
            (LEADING_CATCHMENT, "timeDlay"),  # spread runoff over multiple time steps
            (TRAILING_CATCHMENT, "qInstant"),  # send runoff to the channel this time step
        ):
            run_dir = work / catchment
            shutil.copytree(summa_settings, run_dir)
            decisions = run_dir / "modelDecisions.txt"
            decision_text = re.sub(
                r"(?m)^(subRouting[ \t]+)\S+",
                rf"\g<1>{routing}",
                decisions.read_text(),
                count=1,
            )
            decisions.write_text(decision_text)

            # Use this catchment's copy for settings and output.
            manager = manager_template.replace(example_settings, str(run_dir))
            manager = manager.replace(example_output, str(run_dir))
            (run_dir / "fileManager.txt").write_text(manager.replace(example_root, str(DOMAIN)))

            # attrib_file_HRU_order in settings/<catchment>.input selects the GRU.
            config = run_dir / f"{catchment}.input"
            namelist = (settings / config.name).read_text()
            config.write_text(namelist.replace(example_settings, str(run_dir)))

            row = ids.index(catchment)
            forcing = {
                name: dataset[var][row, 1:RUN_HOURS + 1] for name, var in names.items()
            }
            inputs[catchment] = (config, forcing)
    return inputs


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


# Each catchment's serial run supplies its expected time and runoff at each hour.
def run(bmi, inputs):
    references = {}
    for catchment, (config, forcing) in inputs.items():
        reference_model = initialize(bmi, config)
        references[catchment] = advance_hours(
            bmi, reference_model, forcing, range(RUN_HOURS)
        )
        bmi.finalize(ctypes.byref(reference_model))

    # Advance the leading model first so the workers also differ in model time.
    leading_config, leading_forcing = inputs[LEADING_CATCHMENT]
    trailing_config, trailing_forcing = inputs[TRAILING_CATCHMENT]
    leading_model = initialize(bmi, leading_config)
    trailing_model = initialize(bmi, trailing_config)
    leading_results = advance_hours(
        bmi, leading_model, leading_forcing, range(HEAD_START_HOURS)
    )
    catch_up_start = RUN_HOURS - HEAD_START_HOURS

    # The worker and the main thread start each pair of operations together.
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

        # Use the barrier to give finalization a chance to overlap an update
        # that may be reading the shared snow and ice lookup tables.
        set_forcing(bmi, trailing_model, trailing_forcing, catch_up_start)
        closing = worker.submit(start_together, bmi.finalize, ctypes.byref(leading_model))
        trailing_results.append(start_together(update_and_read, bmi, trailing_model))
        closing.result()

    # Finish the remaining trailing hours after the leading model has finalized.
    trailing_results.extend(
        advance_hours(bmi, trailing_model, trailing_forcing,
                      range(catch_up_start + 1, RUN_HOURS))
    )
    bmi.finalize(ctypes.byref(trailing_model))

    # Compare each catchment with its serial reference
    for catchment, results in [
        (LEADING_CATCHMENT, leading_results), (TRAILING_CATCHMENT, trailing_results)
    ]:
        for hour, expected in enumerate(references[catchment]):
            for variable, wanted in expected.items():
                actual = results[hour][variable]
                if actual != wanted:
                    raise AssertionError(
                        f"{catchment}, hour {hour + 1}, {variable}: "
                        f"expected {wanted}, got {actual}"
                    )
    print(f"PASS: both catchments matched their serial references for all {RUN_HOURS} hours")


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
        run(bmi, prepare_inputs(Path(directory)))
