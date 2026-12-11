# Athabasca bound tests and profile pilot (December 2026)

Do the November bounds on routingGammaShape (lower 2.0) and theta_sat (lower 0.39) limit the
Athabasca SUMMA + mizuRoute calibration? Both parameters sat at these bounds in many November runs.

| Folder / file | What it is |
|---|---|
| `runB_shape1/` | Fortran DDS run B (default start, reject out-of-bound steps, seeds 42-44, 5,000 runs) with routingGammaShape lower bound 1.0. Job 22619409. |
| `runB_theta/` | Same, with theta_sat 0.35-0.65. `TBL_SOILPARM.TBL.diff` lowers critSoilTranspire (REFSMC) to 0.329 for soil classes 2 and 8 so values below ~0.383 pass SUMMA's check. Job 22619433. |
| `runB_shape1.slurm`, `runB_theta.slurm` | Job scripts (3 nodes x 50 ranks, one seed per node). |
| `analyse_bound_tests.py` | Best KGE, failed trials and best parameters for run B and both tests; writes `summary.json`. |
| `plot_bound_tests.py` | Convergence, best KGE per seed and best-parameter positions. |
| `profile_s43/` | Profile pilot (job 22654010): run B's seed 43 best set with one parameter changed at a time (1 baseline + 8 theta_sat + 5 routingGammaShape values with the mean delay fixed). `profile_eval.py` (adapted from `one_eval.py` in Arman's SUMMA Python wrapper, which it needs to run) loops over `profile_params.csv`; `profile_results.csv` holds the KGE of each run; `plot_profiles.py` draws the figure. |

Results (best KGE 2016-2019, seeds 42 / 43 / 44):

| Test | Best KGE | Mean |
|---|---|---|
| Run B, November bounds | 0.880 / 0.897 / 0.887 | 0.888 |
| routingGammaShape >= 1.0 | 0.889 / 0.878 / 0.883 | 0.884 |
| theta_sat >= 0.35 | 0.862 / 0.816 / 0.874 | 0.851 |

Profile pilot: KGE peaks at theta_sat 0.39 (0.896) and falls on both sides; with the mean routing delay
fixed, routingGammaShape below 2.0 gains only ~0.005. Conclusion: keep the November bounds.

Paths in the TOML and slurm files are the Anvil paths used for the runs; adjust them for another machine.
The calibration output (`*_calibration.nc`) and job logs are kept locally.

## Credits

The profile pilot runs through Arman's SUMMA Python wrapper (GitHub: Armanhd, https://github.com/Armanhd/summa/tree/feature/python-wrapper); `profile_eval.py` is adapted from its `one_eval.py`. The DE, CMA-ES and SCE-UA results in PROGRESS.md also come from his wrapper and drivers.
