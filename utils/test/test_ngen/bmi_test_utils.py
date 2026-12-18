"""Prepare bundled SUMMA inputs and call the Fortran BMI bridge."""

import ctypes
import json
from pathlib import Path

from netCDF4 import Dataset

BMI_SUCCESS = 0
BMI_FAILURE = 1


# Each catchment uses its bundled GRU configuration and hourly forcing.
def prepare_inputs(work, case, catchments, realization_file, forcing_file, first_hour,
                   hours):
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

    # Read the requested hours of forcing for each catchment.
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
                name: dataset[var][row, first_hour:first_hour + hours]
                for name, var in names.items()
            }
            inputs[catchment] = (config, forcing)
    return inputs


# Provo starts at 01:00, one hour after the first forcing record.
def prepare_provo_inputs(work, catchments, hours):
    return prepare_inputs(
        work, "domain_provo", catchments,
        "provo_realization_config_w_summa_bmi.json", "forcings.nc",
        first_hour=1, hours=hours,
    )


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
