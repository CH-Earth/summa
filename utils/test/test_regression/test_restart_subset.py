#!/usr/bin/env python3
"""Compare a subset of GRUs with the same GRUs in a full-domain restart run."""

import argparse
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from netCDF4 import Dataset

TESTS = Path(__file__).resolve().parents[1]
PROVO = TESTS / "test_ngen/domain_provo"
GLACIERS = TESTS / "test_calibration/gulkana_wolverine"


def run(exe, output, first, count, settings, forcing, start, end,
        initial="coldState.nc", restart="never"):
    output.mkdir()

    # Both cases use the same input filenames. Adapt a copy of the Provo file manager.
    text = (PROVO / "settings/SUMMA/fileManager.txt").read_text()
    values = {
        "settingsPath": f"{settings}/",
        "forcingPath": f"{forcing}/",
        "outputPath": f"{output}/",
        "simStartTime": start,
        "simEndTime": end,
        "initConditionFile": initial,
    }
    for key, value in values.items():
        text = re.sub(rf"^{key}\s+.*$", f"{key} '{value}'", text, flags=re.MULTILINE)
    manager = output / "fileManager.txt"
    manager.write_text(text)
    subprocess.run(
        [exe, "-m", manager, "-g", str(first), str(count), "-r", restart, "-p", "never"],
        cwd=output, check=True,
    )


def compare(full, subset, frequency, grus, hrus):
    (full_file,) = full.glob(f"*_{frequency}.nc")
    (subset_file,) = subset.glob(f"*_{frequency}.nc")
    with Dataset(full_file) as reference, Dataset(subset_file) as result:
        # Compare stored values, including fill values, without masking or scaling.
        reference.set_auto_maskandscale(False)
        result.set_auto_maskandscale(False)
        ranges = {"gru": grus, "hru": hrus}
        for name, variable in reference.variables.items():
            # Standalone dom and glac coordinates include slots used only by other GRUs.
            # Compare time and all GRU/HRU fields, including domType and glacId.
            if name != "time" and {"gru", "hru"}.isdisjoint(variable.dimensions):
                continue
            index = tuple(ranges.get(dim, slice(None)) for dim in variable.dimensions)
            if variable[index].tobytes() != result[name][:].tobytes():
                raise AssertionError(f"{subset_file.name}: {name} differs from full run")


def main(exe, work):
    # Provo's cold state omits delayed runoff. Write one restart for both runs.
    settings = PROVO / "settings/SUMMA"
    forcing = PROVO / "forcing/SUMMA_input"
    run(exe, work / "spinup", 1, 53, settings, forcing,
        "2017-10-01 01:00", "2017-10-02 00:00", restart="end")
    (restart,) = (work / "spinup").glob("*_restart_*.nc")
    inputs = (settings, forcing, "2017-10-02 01:00", "2017-10-04 00:00", restart)
    full, subset = work / "provo", work / "provo_subset"
    run(exe, full, 1, 53, *inputs)
    run(exe, subset, 11, 10, *inputs)
    for frequency in ("timestep", "day"):
        compare(full, subset, frequency, slice(10, 20), slice(10, 20))
    print("PASS: Provo GRUs 11–20 matched the full restart run bit for bit")

    # Wolverine is the second GRU. Its HRUs (IDs 5, 6, 7) occupy positions 4–6.
    inputs = (GLACIERS / "summa_inputs", GLACIERS / "forcing",
              "2015-10-01 00:00", "2015-10-02 23:00")
    full, subset = work / "glaciers", work / "wolverine"
    run(exe, full, 1, 2, *inputs)
    run(exe, subset, 2, 1, *inputs)
    compare(full, subset, "timestep", slice(1, 2), slice(3, 6))
    print("PASS: Wolverine matched the full Gulkana and Wolverine run bit for bit")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summa", type=Path, help="standalone SUMMA executable")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        main(args.summa.resolve(), Path(directory).resolve())
