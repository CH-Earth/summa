# SUMMA Python Wrapper — Development and Integration Notes

> **Status:** Draft based on the November–December 2026 FIR source inventory. This documents what the standalone wrapper **currently contains**, what the installer changes in a compatible SUMMA checkout, and what must be verified before proposing an upstream PR. Older v4.5 documentation is not an authoritative description of the current code.

## 1. Architecture and responsibility

```text
Python optimizer (DDS / GA / DE / SHADE / L-SHADE / CMA-ES / SCE-UA)
  -> common ParameterSpace and SummaEvaluator (GA currently uses its own evaluator)
  -> python_wrapper/summa_ctypes.py
  -> libsumma.so : C ABI defined by fortran_api/summa_python_api.f90
  -> native SUMMA calibration, coupled SUMMA-mizuRoute evaluation, native NetCDF
```

**SUMMA owns** configuration, parameter names/bounds and log transformations, parameter dependencies/ratios/spatial multipliers, physical feasibility, spin-up, model evaluation, objective calculations, NetCDF calibration output and export of best physical parameter fields. **Python owns** candidate generation, algorithms, run seeds, scores for algorithm consumption, trial bookkeeping and scheduling. Each Python process owns one initialized SUMMA worker; SUMMA global state is not assumed thread-safe.

The Fortran API calls MPI with `MPI_COMM_SELF` for an independent model worker. This **does not** mean that the coupled wrapper currently decomposes one model simulation across multiple MPI ranks. The exp57 workflow supports two execution strategies: pooled Slurm execution using independent Python workers distributed across compute nodes, and the original Slurm array approach using `mpirun -np 1` per task. Neither strategy distributes an individual SUMMA simulation across multiple MPI ranks.

## 2. Current source files and roles

| Repository path | Status / purpose |
|---|---|
| `fortran_api/summa_python_api.f90` | **Required.** Thin C ABI to SUMMA calibration implementation |
| `install_wrapper.py` | **Required.** Install that API into compatible SUMMA tree and modify two CMake files; default dry-run |
| `python_wrapper/summa_ctypes.py` | **Required.** Python ctypes signatures and `SummaModel` lifecycle/output operations |
| `python_wrapper/parameter_space.py` | **Required.** Convert search, physical, and normalized parameter coordinates; bounds from SUMMA |
| `python_wrapper/optimization_core.py` | **Required for DDS/DE/SHADE/L-SHADE/CMA-ES/SCE-UA.** Shared evaluator, weighting, failed-trial handling and native NetCDF recording |
| `python_wrapper/pymoo_calibration/calibration_config.py` | **Required.** Parse scientific calibration TOML and multibasin manifest |
| `python_wrapper/pymoo_calibration/run_calibration.py` | **Required for GA.** Current pymoo GA runner; still has local objective/evaluator logic |
| `python_wrapper/algorithms/custom_dds.py` | **Required for custom DDS.** Uses `dds_optimiser.py` candidate generator |
| `python_wrapper/dds_optimiser.py` | **Required for custom DDS.** Existing DDS sampling logic; also supports older workflows |
| `python_wrapper/algorithms/spotpy_dds.py` | **Required for SPOTPY DDS and SCE-UA.** Shared adapter, selection via `run()` |
| `python_wrapper/algorithms/sceua.py` | **Required for SPOTPY SCE-UA.** Small forwarding entry point into `spotpy_dds.run("sceua")` |
| `python_wrapper/run_sceua_calibration.py` | **Required for enhanced SCE-UA.** Standalone `sceua` package runner with Latin Hypercube Sampling, PCA-based population recovery and external evaluation-budget control |
| `python_wrapper/run_de_calibration.py` | **Required for DE.** SciPy differential evolution runner |
| `python_wrapper/run_adaptive_de_calibration.py` | **Required for SHADE/L-SHADE.** NumPy-based adaptive DE implementation with success-history adaptation and optional linear population reduction |
| `python_wrapper/run_cmaes_calibration.py` | **Required for CMA-ES.** CMA package runner |
| `python_wrapper/algorithms/pymoo_nsga2.py` | **Placeholder.** Raises `NotImplementedError`; not a tested optimizer |
| `python_wrapper/parallel/` | Optional multiprocessing preparation and smoke tests; not the exp57 production backend |
| `python_wrapper/hybrid_ray_mpi/`, `dds_ray_optimiser.py`, `summa_ray_worker.py`, `ray_dds_launcher.py` | Optional/experimental distributed scheduling and Ray/MPI workflows; must be inventoried separately before public release |
| `python_wrapper/python_dds_benchmarks/` | Research benchmarking; includes vendored third-party code and generated per-task configurations; **do not publish wholesale** |
| `utils/` | Existing support utilities; include selectively after confirming runtime dependencies |

Old `.before_*` files, caches, Slurm logs, generated experiment results, per-task resolved configs, installed third-party `vendor/` trees, binaries and scratch files are not source deliverables.

## 3. Fortran API: exposed functions

`summa_python_api.f90` exports these 14 C-bindable functions:

| C symbol | Purpose |
|---|---|
| `summa_py_api_version` | Report wrapper API revision (`675` in current source) |
| `summa_py_set_run_index` | Select independent run index before initialization |
| `summa_py_init` | Initialize MPI context, parse SUMMA TOML, full-domain run mode, spin-up and native calibration adapter |
| `summa_py_nparameters` | Number of sampled parameters |
| `summa_py_get_parameter` | Parameter name, transform, physical and search bounds |
| `summa_py_check_feasibility` | Native parameter constraints |
| `summa_py_evaluate` | Native coupled simulation and objective evaluation |
| `summa_py_get_defaults` | Get physical initial/default candidate values |
| `summa_py_set_optimizer` | Set optimizer name in native output |
| `summa_py_output_open` | Create native calibration NetCDF |
| `summa_py_output_write` | Append attempted candidate, objectives, failure flag and timestamps |
| `summa_py_output_close` | Close calibration NetCDF |
| `summa_py_export_best` | Export best feasible physical parameter fields |
| `summa_py_finalize` | Finalize MPI if owned by the wrapper |

Count the individual `public ::` declarations rather than relying on old inventories. Note that `summa_py_finalize` currently handles MPI finalization, not a demonstrated full reset of all saved Fortran module state; assume one initialization per worker process.

## 4. Exact SUMMA changes made by `install_wrapper.py`

On a **compatible SUMMA calibration checkout** (not an arbitrary SUMMA release), `python install_wrapper.py --summa-source "$SUMMA" --apply` performs:

1. **New file:** `SUMMA/build/source/driver/python_api/summa_python_api.f90` — copied from wrapper `fortran_api/`.
2. **Edit:** `SUMMA/build/source/CMakeLists.txt` — adds `${DRIVER_DIR}/python_api/summa_python_api.f90` immediately before the known `summa_spinup.f90` anchor.
3. **Edit:** `SUMMA/build/CMakeLists.txt` — adds conditional MPI linkage `target_link_libraries(summa PRIVATE PARALLEL_UTILS MPI::MPI_Fortran)` under `if (USE_MPI)` at a verified anchor.

The installer checks the marker `SUMMA_PY_API_PR675`, requires both CMake anchors, avoids duplicate entries and supports a dry-run. It **does not** build SUMMA, install Python packages, or install the native calibration implementation on which this API depends.

**Important upstream integration boundary:** `summa_python_api.f90` calls calibration modules and procedures such as `initialize_parameter_search`, `initialize_summa_calibration_adapter`, `evaluate_objectives`, and `write_physical_trial_parameters`. Before a PR, confirm that all of them exist in the selected `CH-Earth/summa` target branch. If not, those upstream dependencies need their own documented integration or an agreed base commit. The three-file installer change alone is not evidence that stock `develop` can compile the wrapper.

## 5. Verified FIR build details

Environment loader `summa_vpr675_python/load_model_env_fir.sh` uses `StdEnv/2023`, `gcc/12.3`, `openmpi/4.1.5`, `netcdf/4.9.2`, `netcdf-fortran/4.6.1`, `cmake/3.31.0`, `openblas/0.3.24`, plus local SUNDIALS `7.3.0` (`SUNDIALS_ROOT` and `SUNDIALS_DIR`). It fixes numerical thread counts to 1.

The verified `builds/summa_vpr675_python/build_summa.sh` compiles with `-DUSE_MPI=ON`, `-DUSE_SUNDIALS=ON`, `-DUSE_MIZUROUTE=ON`, `-DUSE_TOML=ON`, `-DCMAKE_POSITION_INDEPENDENT_CODE=ON`, `-DCMAKE_BUILD_TYPE=Release`, and `-ffree-line-length-none`; then executes `cmake --build "$BUILD" --target summa --parallel 8`. CMake cache shows `BUILD_SHARED_LIBS=OFF`, but the target produces `libsumma.so`. The inspected shared library was present at `builds/summa_vpr675_python/libsumma.so`; test its exported symbols with `nm -D`.

**Reproducibility note:** FIR module versions and absolute compiler paths should be retained as an example, not hardcoded into the published installer. Document the compatible SUMMA source commit, SUNDIALS, compiler/MPI and linkage as a tested combination.

## 6. Calibration configuration and execution

The exp57 workflow separates scientific configuration, optimizer settings, execution, and output verification:

- **SUMMA scientific TOML:** Defines model inputs, simulation periods, calibration targets, parameter metadata and objectives. `calibration_config.py` only parses metadata; it does not replace native parameter definitions.
- **Optimizer scenario TOML:** Defines algorithm settings, evaluation budget, independent runs and seeds.
- **Manifest TOML:** Maps basin/run combinations to 224 independent calibration tasks in the current CENTURY experiment.
- **Verifier:** Checks native calibration and best-parameter NetCDF files before writing `completion.json`.

### Option A — Pooled Slurm execution (preferred)

The pooled workflow uses `run_production_pool.sh` and `run_production_pool_worker.sh` to execute independent Python/SUMMA calibrations within one multi-node Slurm allocation.

The current configuration requests two nodes, 224 CPU workers (112 per node), and 448 GB of memory per node, equivalent to 4 GB per active worker. Resource requests may vary between scenarios.

**Node-local staging:** Before calibration begins, the launcher copies CENTURY forcing, model inputs, routing files, cold states, observations and common configuration files into `SLURM_TMPDIR` once per node. Workers read these locally staged inputs rather than repeatedly accessing the shared filesystem. Each worker retains private writable state and temporary directories.

The existing manifest determines basin/run assignments. Workers use the same Python optimization algorithms, SUMMA `libsumma.so`, native NetCDF output, verification and completion tracking.

Two-worker GA and SPOTPY SCE-UA pilot tests passed, including node-local staging, coupled simulations, NetCDF verification and best-parameter export. Full-scale pooled execution has also been demonstrated with SCE6. Comparative resource efficiency remains to be evaluated.

The standard pooled launcher supports GA, SciPy DE, CMA-ES and SPOTPY SCE-UA. Additional implementations use dedicated pooled launchers:

| Implementation | Pool launcher | Worker | Verifier |
|---|---|---|---|
| GA, DE, CMA-ES, SPOTPY SCE-UA | `run_production_pool.sh` | `run_production_pool_worker.sh` | `verify_calibration.py` |
| SHADE/L-SHADE | `run_production_pool_ADE.sh` | `run_production_pool_worker_ADE.sh` | `verify_calibration_ADE.py` |
| Enhanced SCE-UA | `run_production_pool_SCE.sh` | `run_production_pool_worker_SCE.sh` | `verify_calibration.py` |

The dedicated launchers preserve the same node-local staging, manifest structure, scientific configuration, and independent calibration workflow.

### Option B — Slurm array execution (previous method)

The original `run_production_array.sh` launches one independent calibration per Slurm array task using `mpirun -np 1`. Each task creates private node-local scratch but reads the CENTURY model inputs from the shared filesystem.

Adaptive DE supports both array and pooled Slurm execution through dedicated ADE launchers and `verify_calibration_ADE.py`. Enhanced SCE-UA currently uses dedicated pooled execution.

Both execution strategies preserve the same scientific model configuration and native calibration interface.

**Portability:** These launchers are FIR- and CENTURY-specific research implementations. Before upstream release, provide sanitized examples without hardcoded HPC paths or resource assumptions and validate them on an independent system.

## 7. Objective values and output

`optimization_core.py` maps each positive-weight KGE/NSE target to `1 - metric`; it takes their weighted mean for single-objective optimizers. Zero-weight targets are excluded from the search score but retained in native output. Infeasible/failed trials are penalized (`1e6`), recorded and counted separately from attempted SUMMA simulations. GA currently duplicates this evaluator logic locally; keep behavior consistent until a tested refactor.

Current primary outputs: `<prefix>_calibration.nc` (native calibration history) and `<prefix>_sample<N>_trialParams.nc` (best physical parameter fields). Experiment launcher outputs additionally include resolved scientific TOML, metadata, completion marker and Slurm logs. Old v4.5 JSON/CSV output claims do not describe this production implementation.

### Calibration output files and completion tracking

Both the pooled and array production launchers generate additional metadata files alongside the native SUMMA NetCDF outputs. The pooled workflow uses `run_production_pool_worker.sh` or its algorithm-specific variants, while the previous array workflow uses `run_production_array.sh` or its ADE variant.

| Output file | Generated by | Purpose |
|---|---|---|
| `<prefix>_calibration.nc` | Optimizer runner via SUMMA native API | Records calibration trials, objective values, parameters, failures, and timestamps. |
| `<prefix>_sample<N>_trialParams.nc` | Optimizer runner via `model.export_best()` | Exports the best calibrated physical parameter fields. |
| `resolved_config.toml` | Production launcher | Preserves the resolved basin-specific SUMMA configuration for reproducibility. May contain temporary execution paths. |
| `run_metadata.json` | Production launcher | Records algorithm, basin, seed, evaluation budget, configuration fingerprint, and Slurm execution metadata. |
| `completion.json` | Production launcher | Written atomically only after NetCDF verification succeeds. Identifies verified runs and prevents unsafe reruns or configuration mismatches. |

**Assessment:** The NetCDF files contain the information required for calibration performance analysis, including KGE, convergence, and failure rates. The JSON and TOML files are not required for these calculations but support reproducibility, auditing, and workflow management. In particular, `completion.json` is required by the current production launcher's completion and restart checks.

The small metadata files introduce negligible overhead compared with model evaluations and should be retained. Slurm logs provide additional execution diagnostics. Older v4.5 JSON/CSV output descriptions do not represent the current production implementation.

### Adaptive Differential Evolution: SHADE and L-SHADE

The wrapper includes two custom adaptive Differential Evolution algorithms implemented in `python_wrapper/run_adaptive_de_calibration.py` using NumPy:

- **SHADE (Success-History based Adaptive Differential Evolution):** Uses `current-to-pbest/1/bin` mutation, binomial crossover, an archive of replaced solutions, and success-history adaptation of mutation factor (F) and crossover rate (CR).
- **L-SHADE (Linear Population Size Reduction SHADE):** Extends SHADE by progressively reducing the population size from its initial value towards four individuals.

Both algorithms use the existing `ParameterSpace`, `SummaEvaluator`, and `SummaModel` interfaces. Candidate generation and adaptation occur in Python, while SUMMA handles parameter feasibility, coupled simulations, objective calculations, and native NetCDF output. Unlike the standard DE implementation (`run_de_calibration.py`), SHADE and L-SHADE do not use SciPy's Differential Evolution implementation.

The native optimizer identifier is set to `differential_evolution` for compatibility with SUMMA. The specific SHADE or L-SHADE algorithm is identified in the Python configuration and experiment metadata.

**FIR experimental configurations (exp57):**

| Scenario | Algorithm | Initial population | Memory size | p-best rate |
|---|---|---:|---:|---:|
| ADE1 | SHADE | 50 | 5 | 0.11 |
| ADE2 | L-SHADE | 50 | 5 | 0.11 |
| ADE3 | L-SHADE | 30 | 5 | 0.11 |
| ADE4 | L-SHADE | 100 | 5 | 0.20 |
| ADE5 | L-SHADE | 20 | 5 | 0.11 |
| ADE6 | L-SHADE | 30 | 5 | 0.20 |

Each scenario uses 5,000 evaluations for two independent runs across 112 CENTURY basins (224 runs per scenario).

Both algorithms passed initial 100-evaluation integration tests, including native NetCDF verification, best-parameter export, and completion tracking. The tests recorded 30 successful evaluations and 70 failed evaluations per algorithm. The initial four-scenario experiment was submitted on FIR on November 30, 2026. Results from ADE1–ADE4 are available, and additional ADE5 and ADE6 experiments are under execution as of December 5, 2026.

For production, adaptive DE uses separate `run_production_array_ADE.sh`, `run_production_pool_ADE.sh`, `run_production_pool_worker_ADE.sh`, and `verify_calibration_ADE.py` scripts to avoid modifying the shared Slurm launchers while other experiments are running.

**Current limitations:** The implementation has been verified operationally but has not yet been established as equivalent to reference SHADE/L-SHADE implementations. Its convergence, handling of infeasible parameter combinations, and performance relative to DDS, SciPy DE, and other optimization methods require further evaluation.

### Enhanced SCE-UA

The wrapper supports two independent implementations of Shuffled Complex Evolution (SCE-UA):

- **SPOTPY SCE-UA:** Implemented through `python_wrapper/algorithms/sceua.py` and the shared `spotpy_dds.py` adapter.
- **Enhanced SCE-UA:** Implemented through `python_wrapper/run_sceua_calibration.py` using the standalone `sceua` package (v0.1.0).

The enhanced implementation introduces Latin Hypercube Sampling (LHS), PCA-based population recovery and enhanced complex evolution. It uses the existing `ParameterSpace`, `SummaEvaluator`, and `SummaModel` interfaces without modifying the Fortran API or SUMMA's scientific calculations.

The native optimizer identifier remains `sceua` for compatibility with the existing NetCDF outputs. The specific implementation is distinguished by the experiment scenario, configuration, and selected Python runner.

**Implementation comparison:**

| Feature | SPOTPY SCE-UA | Enhanced SCE-UA |
|---|---|---|
| Python package | `spotpy` | `sceua==0.1.0` |
| Initialization | Uniform random sampling | Latin Hypercube Sampling |
| Complex evolution | Conventional | Enhanced |
| PCA-based population recovery | No | Yes |
| Search coordinates | Normalized [0, 1] | Normalized [0, 1] |
| Evaluation-budget upper limit | External evaluator | External objective-call counter and evaluator |
| Internal convergence | SPOTPY convergence criteria | Relaxed convergence thresholds |
| SUMMA evaluation interface | Shared | Shared |
| Native NetCDF output | Identical interface | Identical interface |

The enhanced runner includes a compatibility adjustment for SciPy versions earlier than 1.15, translating the `LatinHypercube` constructor's `rng` argument to `seed` when required. This avoids modifying the existing SciPy installation.

**FIR experimental configurations (exp57):**

| Scenario | Implementation | Complexes | Initial population (19 parameters) |
|---|---|---:|---:|
| SCE1 | SPOTPY | 2 | 78 |
| SCE2 | SPOTPY | 4 | 156 |
| SCE3 | SPOTPY | 4 | 156 |
| SCE4 | SPOTPY | 1 | 39 |
| SCE5 | SPOTPY | 2 | 78 |
| SCE6 | SPOTPY | 3 | 117 |
| SCE7 | Enhanced sceua | 2 | 78 |
| SCE8 | Enhanced sceua | 4 | 156 |

Each scenario uses a nominal budget of 5,000 evaluations for two independent runs across 112 CENTURY basins, with seeds 42 and 43.

The initial population size is calculated as `ngs × (2D + 1)`, where `D` is the number of calibration parameters.

SCE7 and SCE8 use reflection coefficient 1.0, contraction coefficient 0.5, PCA frequency 1, and PCA tolerance 0.001. These settings are currently defined within the enhanced Python runner. The scenario TOML records the implementation settings and controls the number of complexes, evaluation budget, and seeds.

The SPOTPY experiments (SCE1–SCE6) utilized approximately 49–62% of their nominal evaluation budget. The enhanced implementation was introduced to investigate whether improved population initialization, search mechanisms and evaluation-budget utilization can improve SCE-UA calibration performance.

All four mathematical benchmark tests for the enhanced implementation (two complex configurations and two seeds) achieved exactly 5,000 objective evaluations. The external budget guard prevents additional SUMMA evaluations beyond the requested limit. Early optimizer termination remains possible and must be checked from actual trial counts.

SCE7 and SCE8 were submitted on FIR on December 5, 2026, using `run_production_pool_SCE.sh`, `run_production_pool_worker_SCE.sh`, and the existing `verify_calibration.py`.

**Current limitations:** The enhanced implementation has passed mathematical benchmarks and launcher previews. End-to-end SUMMA integration, native output verification, and calibration performance remain to be established from the production experiments. Any improvement relative to SPOTPY cannot be attributed exclusively to LHS because several algorithmic mechanisms differ.

## 8. Known constraints and release checks

- **Algorithm readiness:** GA, custom DDS, SPOTPY DDS, SciPy DE, SHADE/L-SHADE, CMA-ES, SPOTPY SCE-UA and enhanced SCE-UA have implemented drivers. Enhanced SCE-UA has passed mathematical benchmarks; SUMMA integration remains under evaluation. NSGA-II remains a placeholder.
- **Budget handling:** Check algorithm-specific population and initial-sampling requirements. The current CMA-ES runner supports a reduced final population when the evaluation budget is not divisible by population size. SCE-UA requires a sufficiently large initial population. Enhanced SCE-UA enforces an external evaluation-budget upper limit. Verify actual attempted evaluation counts, termination conditions and native output for every algorithm.
- **Seed consistency:** Custom DDS currently calculates `seed = args.seed + args.run_index - 1`; GA/DE/CMA-ES/SPOTPY/enhanced SCE-UA use `args.seed`. The production launcher already assigns a run-specific seed. Harmonize and regression-test this before publishing reproducibility claims across algorithms.
- **I/O and staging:** The pooled launcher stages shared CENTURY inputs once per node, reducing repeated shared-filesystem reads. Each worker uses private writable model state and temporary directories. Calibration NetCDF outputs remain on persistent shared storage. Actual performance improvements relative to Slurm arrays have not yet been quantified. Native spin-up and trial simulation can still perform substantial repeated initialization/I/O; do not claim all static model inputs remain resident between trials.
- **MPI/parallelism:** Each Python worker initializes an independent SUMMA instance using `MPI_COMM_SELF`. Pooled Slurm execution distributes independent calibrations across nodes; it does not parallelize individual simulations. Ray/hybrid MPI remains experimental and requires separate benchmarking and validation. Never assume thread safety.
- **State:** Every task needs a private writable restart and working directory. The working exp57 launcher addresses the previously observed `Permission denied` restart issue.
- **Testing:** On a clean environment, verify installer dry run/application, compilation and exported symbols, individual evaluations, algorithm-specific budgets, NetCDF schema/best field export, two independent seeds, node-local staging and pooled multi-worker execution. Two-worker GA and SPOTPY SCE-UA tests passed, and full-scale pooled execution has been demonstrated. Enhanced SCE-UA requires end-to-end SUMMA verification.
- **Repository hygiene:** Exclude `vendor/` copies (subject to license review), `*.before_*`, logs, result NetCDF, task-specific TOML, caches, `.so`, virtual environments, scratch and HPC paths. Preserve original FIR experiments separately.

## 9. Git integration plan

1. Publish the independent `summa_python_wrapper` repository under the developer's GitHub account, without SUMMA source duplication; include source, installer, tested example configurations, tests, and concise documentation.
2. Have a colleague perform clean setup and reproduce small single-basin and multi-basin tests.
3. Open an upstream feature discussion/issue describing the Python C ABI and native calibration dependency requirements.
4. Create a dedicated branch in a **fork of `CH-Earth/summa`** based on the maintainers' agreed base (`develop` is the likely integration target; confirm before preparing the PR).
5. Apply the required source/API/CMake additions and (if needed) compatible native calibration dependencies. Use GitHub's generated PR diff against the agreed base. Avoid changing production experiments in the process.

**Before release**, inventory `utils/`, test scripts and optional Ray/MPI workflows against the real imports so that the final published tree is minimal and accurate. Do not move the working scripts until tests cover the new imports.