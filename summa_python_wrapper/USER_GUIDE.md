# SUMMA Python Wrapper — User Guide

> **Status:** Documentation draft based on the FIR-tested PR675-compatible implementation (November 2026). Replace the example repository URL and verify installation on a clean checkout before treating this as a release guide.

## 1. Purpose

The SUMMA Python wrapper provides a **simple, lightweight interface** that connects Python optimization algorithms to coupled SUMMA–mizuRoute through the compiled `libsumma.so` library. **It uses SUMMA's existing simulation and calibration routines without modifying the underlying model calculations or introducing additional input/output (I/O) operations during parameter evaluations.** It also uses SUMMA's native TOML configuration files, ensuring consistency with the original model setup.

**SUMMA** handles parameter definitions, transformations, physical constraints, simulations, and objective calculations, while **Python** generates candidate parameter sets and manages the optimization process. The wrapper avoids launching a new SUMMA executable for each trial, and each independent calibration runs in a separate process.

## 2. Requirementsa

- A compatible **SUMMA calibration source** containing the native modules called by `fortran_api/summa_python_api.f90` (the FIR implementation is associated with commit `98b8450423b6b4558c855363772f5b3c6b315cd7`). The wrapper does **not** supply or replace SUMMA itself.
- CMake, C/Fortran compiler, MPI, NetCDF C/Fortran; SUNDIALS and mizuRoute for the tested coupled configuration.
- Python **3.11 or newer** (`tomllib` is used), plus `numpy`; algorithm-specific packages: `pymoo` (GA), `scipy` (DE), `cma` (CMA-ES), `spotpy` (SPOTPY DDS/SCE-UA), and `sceua==0.1.0` (enhanced SCE-UA). Custom DDS, SHADE and L-SHADE use NumPy.
- Working model input data and observations for the selected basin.

**Verified FIR software environment:** `StdEnv/2023`, `gcc/12.3`, `openmpi/4.1.5`, `netcdf/4.9.2`, `netcdf-fortran/4.6.1`, `cmake/3.31.0`, `openblas/0.3.24`, locally built SUNDIALS 7.3.0. Adapt module names to your system.


## 3. Download SUMMA and the Python wrapper

The Python wrapper is installed alongside SUMMA. You need to download two repositories:

1. **SUMMA:** The hydrological model and its native calibration routines.
2. **SUMMA Python Wrapper:** The Python interface, optimization algorithms, and installation script.

First, create a working directory:

```bash
mkdir -p ~/summa_workspace
cd ~/summa_workspace
```

Clone SUMMA and select the compatible development branch:

```bash
git clone https://github.com/CH-Earth/summa.git summa
cd summa
git checkout develop
cd ..
```

Clone the Python wrapper:

```bash
git clone https://github.com/Armanhd/summa_python_wrapper.git
```

**Note:** The wrapper repository URL is proposed and should be updated once the repository is published. Use a verified compatible SUMMA revision; the latest `develop` commit is not automatically guaranteed to work.

Create a separate directory for compiling SUMMA:

```bash
mkdir -p build/summa_python
```

Your directory structure should now look like this:

```text
summa_workspace/
├── summa/                 # SUMMA source code
├── summa_python_wrapper/  # Python wrapper source code
└── build/
    └── summa_python/      # Compilation directory
```

Finally, define the paths used throughout this guide:

```bash
export SUMMA="$HOME/summa_workspace/summa"
export WRAPPER="$HOME/summa_workspace/summa_python_wrapper"
export BUILD="$HOME/summa_workspace/build/summa_python"
```

These paths will be used in the following steps to install the Python interface, compile `libsumma.so`, and run calibration.

**Do not compile SUMMA yet.** The next section explains how to install the Fortran API into the SUMMA source tree before building the shared library.


## 4. Load model libraries and Python environment

For the validated FIR environment:

```bash
source /path/to/summa/load_model_env_fir.sh
# For runs on FIR, the production launcher additionally loads scipy-stack/2024b
```

On a different system, load matching compiler/MPI/NetCDF/SUNDIALS modules and install Python dependencies in a dedicated environment:

```bash
python3 -m venv /path/to/venv
source /path/to/venv/bin/activate
python -m pip install numpy scipy pymoo cma spotpy
python --version
```

For enhanced SCE-UA, additionally install:

    python -m pip install sceua==0.1.0

The enhanced SCE-UA runner includes a compatibility adjustment for the Latin Hypercube Sampling interface in SciPy versions earlier than 1.15.

Use a Python runtime and shared libraries compatible with the compiled Fortran library. The **environment loader** sets software/library paths; the **scientific TOML** below does not load software modules.

## 5. Install the Fortran API and compile `libsumma.so`

The installer copies one Fortran file and updates SUMMA's two CMake files. It is dry-run by default; it does **not** compile the model or install Python packages.

```bash
python "$WRAPPER/install_wrapper.py" --summa-source "$SUMMA"
python "$WRAPPER/install_wrapper.py" --summa-source "$SUMMA" --apply
```

For the tested coupled MPI/SUNDIALS/TOML configuration, the relevant CMake options were:

```bash
mkdir -p "$BUILD"
cmake -S "$SUMMA/build" -B "$BUILD" \
  -DCMAKE_Fortran_COMPILER="$(command -v gfortran)" \
  -DCMAKE_C_COMPILER="$(command -v gcc)" \
  -DCMAKE_CXX_COMPILER="$(command -v g++)" \
  -DCMAKE_Fortran_FLAGS='-ffree-line-length-none' \
  -DUSE_MPI=ON -DUSE_SUNDIALS=ON \
  -DUSE_MIZUROUTE=ON -DUSE_TOML=ON \
  -DSUNDIALS_DIR="$SUNDIALS_DIR" \
  -DCMAKE_PREFIX_PATH="$SUNDIALS_ROOT" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_POSITION_INDEPENDENT_CODE=ON
cmake --build "$BUILD" --target summa --parallel 8
nm -D "$BUILD/libsumma.so" | grep summa_py_
```

The tested FIR build had `BUILD_SHARED_LIBS=OFF`, yet produced `libsumma.so` as its `summa` target. Do not assume that setting `BUILD_SHARED_LIBS=ON` is required. If reusing a prior CMake build directory, confirm that the Python API source was discovered and compiled.

## 6. Prepare and validate a basin

Prepare ordinary SUMMA/mizuRoute inputs first: forcings, attributes, model decisions and parameter tables, cold-state file, mizuRoute routing/topology and HRU-to-reach mapping, streamflow observations, and a valid SUMMA calibration TOML. Check forcing/attribute HRU IDs and the routed outlet. Run and validate a normal coupled model simulation before debugging the Python optimizer.

For calibration, `write_timeseries = false` reduces repeated trial output. Do not confuse this switch with native **calibration NetCDF**, which is recorded separately.

## 7. Configure scientific calibration (SUMMA TOML)

The SUMMA TOML specifies the case, simulation and spin-up periods, file paths, mizuRoute coupling, observations, calibration targets/weights, and native parameter definitions. The current `pymoo_calibration/calibration_config.py` *reads* this file; it does **not** define parameter bounds. SUMMA supplies physical parameter names, bounds, log transforms, ratios and feasibility checks.

Important: **`state_path` must be writable for restart output**. In the tested Slurm launcher, the cold-state input is symlinked into a private node-local `summa_state` directory and the rendered TOML points there; the trial `output_path` is also redirected to scratch. Do not point multiple tasks at one writable restart directory.

## 8. Verify one Python evaluation

Before running a calibration, verify that the compiled SUMMA library exposes the required Python API functions:

```bash
nm -D "$BUILD/libsumma.so" | grep -E 'summa_py_(init|evaluate|get_parameter)'
```

After checking the exported symbols, perform a short calibration using one of the supported optimizer scripts. A passing end-to-end evaluation must load the library, initialize SUMMA, obtain parameters, check feasibility, and return finite objective values from coupled SUMMA–mizuRoute.

## 9. Run one calibration

The current drivers accept `--config`, `--library`, `--output-prefix`, `--n-evaluations`, `--run-index`, `--seed` and `--dry-run`. Use a **concrete, fully resolved** model TOML (not the placeholder template). An example:

```bash
export PYWRAP="$WRAPPER/python_wrapper"
export CONFIG=/path/to/resolved_summa_config.toml
export LIB="$BUILD/libsumma.so"
mkdir -p /path/to/results

python "$PYWRAP/pymoo_calibration/run_calibration.py" \
  --config "$CONFIG" --library "$LIB" \
  --output-prefix /path/to/results/GA_test \
  --n-evaluations 20 --population-size 10 \
  --seed 42 --run-index 1 --dry-run
```

Remove `--dry-run` **only after** the one-evaluation test and writable-path checks pass. Use unique output prefixes for each run.

| Algorithm | Current entry-point | Main options in addition to common options |
|---|---|---|
| Custom DDS | `algorithms/custom_dds.py` | `--perturbation-scale`, `--boundary-method reflect\|reject`, `--max-attempts` |
| SPOTPY DDS | `algorithms/spotpy_dds.py` | `--perturbation-scale` |
| GA (pymoo) | `pymoo_calibration/run_calibration.py` | `--population-size`, `--crossover-prob`, `--crossover-eta`, `--mutation-prob`, `--mutation-eta` |
| Differential Evolution (SciPy) | `run_de_calibration.py` | `--population-size`, `--strategy`, `--mutation`, `--crossover` |
| CMA-ES | `run_cmaes_calibration.py` | `--population-size`, `--sigma` |
| SCE-UA (SPOTPY) | `algorithms/sceua.py` | `--ngs`, `--kstop`, `--peps`, `--pcento` |
| Enhanced SCE-UA (sceua) | `run_sceua_calibration.py` | `--ngs` |

**Currently unavailable:** `algorithms/pymoo_nsga2.py` raises `NotImplementedError`; do not advertise NSGA-II as operational. GA and CMA-ES currently require the evaluation budget to be divisible by population size. For custom DDS, check seed conventions: its script currently adds `run_index - 1` to the given seed, while other inspected drivers use the supplied seed directly; this should be harmonized before final release.

### Adaptive Differential Evolution: SHADE and L-SHADE

The wrapper supports two adaptive Differential Evolution algorithms implemented directly in NumPy:

- **SHADE:** Adapts mutation and crossover parameters based on successful candidate solutions.
- **L-SHADE:** Extends SHADE by gradually reducing the population size during optimization.

Both algorithms use SUMMA's existing parameter definitions, physical feasibility constraints, objective functions, and NetCDF output interface. They are independent of the SciPy Differential Evolution implementation.

**Available settings:**

| Option | Description |
|---|---|
| `--algorithm` | `shade` or `lshade` |
| `--population-size` | Initial population size (minimum 4) |
| `--memory-size` | Number of adaptation memory entries |
| `--p-best-rate` | Fraction of the best-ranked population used for p-best selection |
| `--n-evaluations` | Total evaluation budget, including failed trials |
| `--seed` | Random seed |

**Example: Running L-SHADE**

```bash
python "$PYWRAP/run_adaptive_de_calibration.py" \
  --config "$CONFIG" \
  --library "$LIB" \
  --output-prefix /path/to/results/LSHADE_test \
  --algorithm lshade \
  --n-evaluations 5000 \
  --population-size 50 \
  --memory-size 5 \
  --p-best-rate 0.11 \
  --seed 42 \
  --run-index 1 \
  --dry-run
```

Remove `--dry-run` after validating the model configuration and writable output directories.

**Tested FIR configurations:**

| Scenario | Algorithm | Population | Memory | p-best rate |
|---|---|---:|---:|---:|
| ADE1 | SHADE | 50 | 5 | 0.11 |
| ADE2 | L-SHADE | 50 | 5 | 0.11 |
| ADE3 | L-SHADE | 30 | 5 | 0.11 |
| ADE4 | L-SHADE | 100 | 5 | 0.20 |

Both algorithms successfully completed initial 100-evaluation integration tests, including output verification. Full experiments involving 112 CENTURY basins, two runs per basin, and 5,000 evaluations per run were submitted on FIR in November 2026.

The initial tests confirm that SHADE and L-SHADE work with the SUMMA Python interface. They do not demonstrate improved calibration performance compared with other algorithms.

For FIR multi-basin experiments, SHADE and L-SHADE use the separate `run_production_array_ADE.sh` launcher and `verify_calibration_ADE.py` verifier.

### Enhanced SCE-UA

The wrapper supports an alternative SCE-UA implementation through the `sceua` package (v0.1.0). It uses Latin Hypercube Sampling (LHS), PCA-based population recovery and enhanced complex evolution. It preserves the existing SUMMA parameter definitions, physical constraints, objective functions and native NetCDF outputs.

Example:

```bash
python "$PYWRAP/run_sceua_calibration.py" \
  --config "$CONFIG" \
  --library "$LIB" \
  --output-prefix /path/to/results/SCEUA_test \
  --n-evaluations 5000 \
  --ngs 2 \
  --seed 42 \
  --run-index 1 \
  --dry-run
```

The initial population contains `ngs × (2D + 1)` candidates, where `D` is the number of calibration parameters. The runner enforces the evaluation-budget upper limit independently of the optimizer.

For FIR multi-basin experiments, enhanced SCE-UA uses `run_production_pool_SCE.sh` and `run_production_pool_worker_SCE.sh`.


## 10. Run multiple basins with Slurm

The FIR-tested `exp57/settings/` workflow separates the scientific SUMMA TOML, optimizer scenario TOML, basin manifest, Slurm launcher, and NetCDF verifier. Two execution strategies are available.

### Option A — Pooled Slurm execution with node-local staging (recommended)

The pooled workflow uses `run_production_pool.sh` and `run_production_pool_worker.sh`. It allocates multiple CPUs within one Slurm job and distributes independent basin/run calibrations using the existing `manifest.toml`.

**Key features:**

- Stages CENTURY forcing, model inputs, routing files, cold states, common inputs, and observations into `SLURM_TMPDIR` **once per compute node**.
- Workers read shared input files from node-local storage, reducing repeated access to the shared filesystem.
- Each worker uses a private writable restart and temporary directory.
- Uses the existing Python optimizers, SUMMA `libsumma.so`, and NetCDF verifier.
- Writes verified calibration results and `completion.json` to persistent shared storage.

The current exp57 configuration requests **2 nodes, 224 CPU workers (112 per node), and 4 GB per CPU**. Two-worker GA and SCE-UA tests passed successfully; full-scale performance and resource usage require further evaluation.

**Example: Create and run a new GA7 scenario**

First, copy an existing configuration and assign a unique scenario ID:

```bash
EXP="/home/armanhad/projects/rrg-mclark/armanhad/hydro_models/experiments/century/MM/exp57"

cd "$EXP/settings"
cp scenario_GA1.toml scenario_GA7.toml
sed -i 's/scenario_id = "GA1"/scenario_id = "GA7"/' scenario_GA7.toml
nano scenario_GA7.toml
```

Keep the same manifest, evaluation budget, and seeds for directly comparable experiments.

Preview the first and last manifest tasks without executing SUMMA:

```bash
ALGORITHM=ga \
SCENARIO_CONFIG="$EXP/settings/scenario_GA7.toml" \
bash "$EXP/settings/run_production_pool.sh" --preview
```

After verifying the configuration and checking that the output directory is unused, submit the calibration:

```bash
sbatch \
  --job-name=exp57_GA7_pool \
  --export="ALL,ALGORITHM=ga,SCENARIO_CONFIG=$EXP/settings/scenario_GA7.toml" \
  "$EXP/settings/run_production_pool.sh" --run
```

Monitor execution:

```bash
squeue -u "$USER" -n exp57_GA7_pool
```

After completion, count verified runs:

```bash
find "$EXP/results/production/GA7/ga" \
  -name completion.json | wc -l
```

For 112 basins and two independent runs, the expected result is **224 verified calibrations**.

The standard pooled launcher supports GA, SciPy DE, CMA-ES and SPOTPY SCE-UA. SHADE/L-SHADE use `run_production_pool_ADE.sh` and `run_production_pool_worker_ADE.sh`, while enhanced SCE-UA uses `run_production_pool_SCE.sh` and `run_production_pool_worker_SCE.sh`. All retain the same node-local staging and independent calibration workflow.

### Option B — Slurm array execution (previous method)

The original `run_production_array.sh` launches one independent calibration per Slurm array task. Each task receives one CPU, creates private node-local scratch, and reads CENTURY model inputs from the shared filesystem.

Example:

```bash
sbatch --array=0-223%64 \
  --export="ALL,SCENARIO_CONFIG=$EXP/settings/scenario_GA7.toml,ALGORITHM=ga" \
  "$EXP/settings/run_production_array.sh" --run
```

Here, `%64` limits execution to 64 concurrent array tasks.

**Comparison of execution strategies:**

| Feature | Option A: Pooled | Option B: Array |
|---|---|---|
| Slurm allocation | One multi-node job | Multiple array tasks |
| Concurrent workers | 224 requested | Configurable array limit |
| CENTURY inputs | Staged once per node | Read from shared filesystem |
| Writable model state | Private per worker | Private per task |
| Manifest | Existing `manifest.toml` | Same |
| Optimizer and SUMMA code | Existing | Same |
| Results | NetCDF + `completion.json` | Same |

**Recommendation:** Use pooled execution for new FIR multi-basin experiments after validating available resources and algorithm compatibility. Retain Slurm arrays as an alternative for smaller runs, incremental execution, or when a multi-node allocation is unavailable.

Both launchers are currently FIR- and CENTURY-specific research workflows, not portable general-purpose utilities. Adapt paths, resources, and environment settings before using them on another HPC system.


## 11. Results and verification

A successful individual optimizer run normally creates:

- `<prefix>_calibration.nc` — native trial-by-trial parameter/objective history (including failed trial flags).
- `<prefix>_sample<N>_trialParams.nc` — best accepted **physical** parameter fields.
- Logs — progress, trial counts, failed/infeasible trials, best score, and errors.

The tested multi-basin Slurm workflow additionally records `resolved_config.toml`, `run_metadata.json` and, **only after NetCDF verification**, `completion.json`. These metadata files belong to the experiment launcher, not the core model API.

The shared optimization score is the weighted mean of `(1 - KGE)` or `(1 - NSE)` for positively weighted targets; zero-weight diagnostics remain in native outputs. Some failed/infeasible candidates are expected in an optimizer and are not synonymous with a failed Slurm job. After calibration, replay the best physical parameters in a normal model run and review streamflow and diagnostics.

## 12. Troubleshooting

| Symptom | Check |
|---|---|
| Missing `summa_py_*` symbols | Installer application, CMake driver source list, clean/reconfigured build |
| `libsumma.so` load error | Matching MPI/NetCDF/SUNDIALS environment and `LD_LIBRARY_PATH` |
| Initialization fails | TOML, input paths, cold state, native model setup, correct outlet/remapping |
| `Permission denied` in `summa_writeOutputFiles` | Writable `state_path` and separate per-task scratch; do not write restarts to shared inputs |
| Excessive trial NetCDF/time-series I/O | `write_timeseries=false`; private model output path |
| Optimizer budget error | GA/CMA population divisibility; SCE-UA initial-complex minimum |
| Existing output blocks rerun | Drivers deliberately refuse overwriting existing NetCDF; inspect/backup before rerun |
| Failed trial count is high | Feasibility constraints, bounds, objective coverage, model errors and penalty logic |
| SCE-UA `LatinHypercube` rejects `rng` | Check SciPy compatibility and the adjustment in `run_sceua_calibration.py` |

**Release check:** Clean-install and smoke-test this guide on an independent computer/HPC environment before publication. Ray/hybrid MPI benchmarking and legacy DDS benchmark trees are separate developer topics, not prerequisites for this guide.
