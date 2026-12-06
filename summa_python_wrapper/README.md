# SUMMA Python Wrapper

A lightweight Python optimization interface for [SUMMA](https://github.com/CH-Earth/summa), including coupled SUMMA–mizuRoute calibration.

**SUMMA is the main hydrological modelling code.** This optional wrapper connects Python optimizers to SUMMA through the compiled `libsumma.so` library. It uses SUMMA's native TOML configuration, parameter definitions, physical constraints, model simulations, objective calculations and NetCDF outputs without changing their scientific implementation. Python manages candidate generation and optimization.

## Supported optimization algorithms

| Algorithm | Implementation |
|---|---|
| Dynamically Dimensioned Search (DDS) | Custom Python implementation |
| DDS | SPOTPY |
| Genetic Algorithm (GA) | pymoo |
| Differential Evolution (DE) | SciPy |
| SHADE | Custom NumPy implementation |
| L-SHADE | Custom NumPy implementation |
| CMA-ES | cma |
| SCE-UA | SPOTPY |
| Enhanced SCE-UA | sceua (Latin Hypercube Sampling and PCA-based population recovery) |

**Python dependencies:** Python 3.11+, `numpy`, `scipy`, `pymoo`, `cma`, `spotpy`, `sceua==0.1.0`; `mpi4py` is used in supported HPC workflows. Native dependencies include MPI, NetCDF, SUNDIALS and mizuRoute for the tested coupled SUMMA configuration.

## Parallel calibration

The FIR-tested workflow supports two Slurm execution strategies:

- **Option A — Pooled Slurm (preferred):** Runs independent calibrations in one multi-node allocation, staging CENTURY model inputs into node-local scratch once per node to reduce shared-filesystem I/O.
- **Option B — Slurm arrays:** Runs one calibration per array task, with private scratch and shared-filesystem model inputs.

Both strategies preserve SUMMA's native calculations, independent run seeds, NetCDF outputs and completion verification. Full-scale performance comparisons remain under evaluation.

## Documentation

- [User guide](USER_GUIDE.md) — installation, configuration, optimization and Slurm execution
- [Development notes](DEVELOPMENT.md) — architecture, source files, native API and integration details

## Development status

The wrapper is under active development and testing before a proposed contribution to the [CH-Earth SUMMA repository](https://github.com/CH-Earth/summa), potentially through a pull request to `develop`.

The enhanced SCE-UA implementation has passed mathematical benchmark tests, including evaluation-budget verification. End-to-end SUMMA calibration experiments are under evaluation.

**It is not yet part of the official SUMMA repository.** NSGA-II is not currently implemented. The pooled Slurm launchers are FIR-specific research examples and require adaptation for other HPC environments.