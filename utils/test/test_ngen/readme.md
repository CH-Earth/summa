# SUMMA case studies
This folder contains a case study to show how a typical SUMMA setup looks in the NextGen setup. The folder serves a double purpose as a way to track default versions of certain input files, such as the Noah-MP tables and spatially constant parameter files. These files are in /settings/SUMMA.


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

## Testing concurrent BMI instances

The [Python test driver](test_concurrent_bmi_instances.py) runs two Provo catchments individually, then concurrently with one six hours ahead. To exercise different settings between the two model instances, the leading catchment (`cat-2863625`) uses delayed routing (`timeDlay`) and the trailing catchment (`cat-2863819`) uses instantaneous routing (`qInstant`). When the leading instance finishes, the two threads start its finalization and the trailing instance’s next update together. The trailing instance completes its last five hours after finalization. The test compares each catchment’s model time and runoff with its own serial reference at every time step.

The test requires a Python environment with `netCDF4` installed (for example, the [included `ngen` Conda environment](python_env/environment.yml)) and a SUMMA BMI library built with `-DUSE_NEXTGEN=ON`, `-DSUMMA_ENABLE_OPENMP=ON`, and the default host-managed forcing and output (`-DUSE_NGEN_FORCING=ON -DUSE_NGEN_OUTPUT=ON`).

Run the following command from the repository root, replacing `build/cmake_build` if you used a different build directory, and `.so` with `.dylib` if you are using macOS:

```sh
python3 utils/test/test_ngen/test_concurrent_bmi_instances.py build/cmake_build/libsummabmi.so
```
