# SUMMA case studies
This folder contains a case study to show how a typical SUMMA setup looks in the NextGen setup.The folder serves a double purpose as a way to track default versions of certain input files, such as the Noah-MP tables and spatially constant parameter files. These files are in /settings/SUMMA.


## Settings
The SUMMA folder contains the setting some files that typically do not change for different model applications. Currently these include:
- `TBL_GENPARM.TBL`: lookup table for general parameters (legacy, currently unused)
- `TBL_MPTABLE.TBL`: lookup table for vegetation parameters
- `TBL_SOILPARM.TBL`: lookup table for soil parameters
- `TBL_VEGPARM.TBL`: lookup table for vegetation parameters

## Routing
`domain_provo` and `gauge_01073000` include realization configs that route through
ngen with t-route (`*_routing.json` / `provo_routing.yaml`), reading the real
hydrofabric network directly from the domain's `.gpkg` file. For routing the
same domains with SUMMA's built-in mizuRoute coupling instead (either a
synthetic network, or the same real hydrofabric network for comparison against
a t-route run), see [`../test_mizuroute/`](../test_mizuroute/README.md).

## BMI failures

[`test_bmi_failures.py`](test_bmi_failures.py) checks that the host receives `BMI_FAILURE` and can finalize the instance after each of three errors.

- **Initialization.** The host passes a missing namelist to `initialize`.
- **Update.** A directory at the Provo time step output path prevents SUMMA from creating the NetCDF file after it opens the daily file. The test checks that `update` returns with model time still at zero.
- **Update until.** On a separate instance, the host calls `update_until` with a target of 7,200 seconds. The same output error occurs during the first hourly update. The test checks that `update_until` returns the failure with model time still at zero.

Build the SUMMA BMI shared library (`libsummabmi.so` on Linux or `libsummabmi.dylib` on macOS) with `USE_NEXTGEN=ON`, `USE_NGEN_FORCING=ON`, and `USE_NGEN_OUTPUT=OFF` so that SUMMA writes its own output. The Python environment needs `netCDF4`, listed in `python_env/environment.yml`. Run the tests from this directory with the path to the shared library.

```bash
python test_bmi_failures.py /path/to/libsummabmi.dylib
```

## Multiple BMI instances

[`test_multiple_bmi_instances.py`](test_multiple_bmi_instances.py) runs two regression tests in one process. At each of 48 hourly updates, the tests compare the bytes returned by BMI for model time (`double`) and runoff (`float`) with the corresponding serial reference. Each test prints `PASS` if all values match bit for bit.

- **Sequential cases.** The test runs gauge 01073000 to obtain a reference, finalizes it, and initializes two Provo GRUs. Provo’s temporary `statePath` contains an empty file with the same name as the gauge’s initial conditions file. Gauge initialization must return `BMI_FAILURE` while both GRUs are active and again after one finalizes. The remaining GRU advances for 48 hours and finalizes. The gauge omits `statePath`, so it must then read its own file from `settingsPath` and reproduce the reference bit for bit.
- **Concurrent instances.** Two Provo GRUs share a file manager. The leading GRU advances six hours before the trailing GRU initializes, with all other BMI calls paused during initialization. The two GRUs then advance on separate host threads. A barrier allows finalization of the leading GRU to overlap with an update of the trailing GRU. The trailing GRU completes its final five updates after the leading GRU has finalized.

Build the SUMMA BMI shared library (`libsummabmi.so` on Linux or `libsummabmi.dylib` on macOS) with `USE_NEXTGEN=ON`, `USE_OPENMP=ON`, `USE_NGEN_FORCING=ON`, and `USE_NGEN_OUTPUT=ON`, without mizuRoute coupling. The Python environment needs `netCDF4`, listed in `python_env/environment.yml`. Run both tests from this directory with the path to the shared library.

```bash
OMP_NUM_THREADS=1 python test_multiple_bmi_instances.py /path/to/libsummabmi.dylib
```

The Python test driver's threads provide the concurrency; `OMP_NUM_THREADS=1` avoids creating additional OpenMP workers within each GRU update.
