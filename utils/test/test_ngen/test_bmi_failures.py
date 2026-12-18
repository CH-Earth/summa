"""Check that a BMI host can finalize SUMMA after initialization or update fails."""

import argparse
import ctypes
from pathlib import Path
from tempfile import TemporaryDirectory

from bmi_test_utils import (
    BMI_FAILURE, check_bmi_status, initialize, prepare_inputs, set_forcing,
)

CATCHMENT = "cat-2863625"


# A missing namelist prevents SUMMA from initializing its output files and timers.
# The host must still be able to finalize the registered instance.
def test_failed_initialization(bmi):
    with TemporaryDirectory() as directory:
        config = Path(directory) / "missing.input"
        model = initialize(bmi, config, expected_status=BMI_FAILURE)
        bmi.finalize(ctypes.byref(model))
    print("PASS: finalized the instance after initialize returned BMI_FAILURE")


# Exercise update and update_until on separate instances. Both should report
# the first hour's output error without advancing the BMI clock.
def test_failed_update(bmi, update, *args):
    with TemporaryDirectory() as directory:
        inputs = prepare_inputs(
            Path(directory), "domain_provo", (CATCHMENT,),
            "provo_realization_config_w_summa_bmi.json", "forcings.nc",
            first_hour=1, hours=1,
        )
        config, forcing = inputs[CATCHMENT]

        # Let SUMMA create the daily file, then block NetCDF from creating
        # the time step file by placing a directory at its output path.
        (config.parent / "run_1_G01-01_timestep.nc").mkdir()
        model = initialize(bmi, config)
        try:
            set_forcing(bmi, model, forcing, 0)
            status = update(ctypes.byref(model), *args)
            if status != BMI_FAILURE:
                raise AssertionError(
                    f"{update.__name__} returned {status}, expected BMI_FAILURE"
                )

            time = ctypes.c_double()
            bmi.get_current_time(ctypes.byref(model), ctypes.byref(time))
            if time.value != 0.0:
                raise AssertionError(f"{update.__name__} advanced time to {time.value} s")
        finally:
            bmi.finalize(ctypes.byref(model))
    print(f"PASS: finalized after {update.__name__} returned BMI_FAILURE at time zero")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, help="SUMMA BMI library with native output")
    args = parser.parse_args()

    bmi = ctypes.CDLL(str(args.library.resolve()))
    # The tests check the return status of initialize, update, and update_until.
    for function in (
        bmi.register_bmi, bmi.set_value_float, bmi.get_current_time, bmi.finalize,
    ):
        function.errcheck = check_bmi_status

    test_failed_initialization(bmi)
    test_failed_update(bmi, bmi.update)

    # Request two hourly updates so the first failure must propagate to the host.
    target = ctypes.c_double(7200.0)
    test_failed_update(bmi, bmi.update_until, ctypes.byref(target))
