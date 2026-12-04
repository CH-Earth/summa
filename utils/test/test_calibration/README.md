# test_calibration

Tests and worked examples for SUMMA's parameter calibration (`summa[_sundials]_opt.exe`).

## Requirements

Calibration needs an executable built with **both** `-DUSE_MPI=ON` and `-DUSE_MIZUROUTE=ON`.

MPI is what builds the calibration driver in the first place, and it is how trials are run
concurrently: one rank coordinates, the others evaluate parameter sets.

mizuRoute is needed because the objective function compares *routed streamflow* against gauge
observations, and routed streamflow is produced by mizuRoute. In a build without it the
simulated flow series is never filled, so there is nothing to score. This is a real constraint
of the current design, not a property of these tests.

Set `OPENBLAS_NUM_THREADS=1` (the test scripts do). SUMMA's matrices are too small for threaded
BLAS to help, and each rank's idle OpenBLAS threads spin on cores the other ranks need.

## Calibration targets

A calibration scores each parameter trial against one or more **targets**. A target names an observed
series, the simulated variable it is compared against, and the metric that scores the two together.

A configuration that names no target is calibrating the one streamflow series in `[observations]`, and
is read as a calibration with exactly one target - which is what every configuration written before
targets existed does, unchanged. To score a trial against more than one thing, list the targets:

```toml
[[calibration.target]]
name      = "discharge"
variable  = "streamflow"
obs_file  = "CAN_05BB001_daily_flow_observations.nc"
vname_obs = "q_obs"
metric    = "kge"
weight    = 1.0

[[calibration.target]]
name      = "discharge_error"
variable  = "streamflow"
obs_file  = "CAN_05BB001_daily_flow_observations.nc"
metric    = "rmse"
weight    = 0.1
```

Only `obs_file` is required. `obs_path`, `vname_obs`, `metric` and `obs_transform` fall back to the
`[observations]` and `[calibration]` settings when a target does not state its own.

Each trial runs the model **once** and scores that one simulation against every target, because the
targets are different views of the same simulation and have to come from the same run to be
comparable. The trials file records every target's value: `objective` gains a `target` dimension, and
`target_name` labels it.

DDS searches on one number, so it collapses the targets into a weighted sum. Targets are oriented
before they are combined - efficiencies (KGE, KGE', NSE) count as they stand, error metrics (MAE,
RMSE) count negatively - so a larger sum is always a better fit whatever mix of metrics is used. With
a single target of weight one that sum is the metric itself, which is exactly what DDS maximized
before targets existed.

A target with `weight = 0.0` is a diagnostic: it is scored and saved with the others but takes no part
in the search. A diagnostic that cannot be computed (say, a constant series, or a logarithm of a zero
flow) is saved as missing and logged, and the trial stands; the same failure in a target with a
positive weight fails the trial. Weights must be finite and not negative, at least one must be
positive, and NSGA-II does not take diagnostics, since every target it is given is an objective. The
trials file records `target_weight` beside `target_name`.

`obs_transform = "boxcox"` uses the exponent `boxcox_lambda`, 0.25 unless a target or `[calibration]`
sets it (the target's wins). At `boxcox_lambda = 0.0` it is the plain logarithm, without the small
offset `obs_transform = "log"` adds. A zero exponent or a negative one cannot take a zero flow, so a
series with zeros is undefined there. The trials file records `target_boxcox_lambda`.

`variable` accepts `streamflow` (or `discharge`) for the routed flow mizuRoute produces, or the name
of any variable SUMMA knows - `basin__StorageChange`, `scalarAquiferStorage`, `lowerBoundHead`. A name
SUMMA does not know is refused when the calibration starts, rather than after a simulation has been
paid for.

### Which part of the domain a target scores

By default a SUMMA variable is collected as an area-weighted mean over the whole domain, and
`streamflow` is taken at the network outlet. That is right for a single basin and wrong for anything
else: two basins in one domain hold their own storage, and a gauge sits on one reach.
A target can name the unit it scores, by the id the domain or the river network gives it:

```toml
[[calibration.target]]
name         = "gulkana_storage"
variable     = "basin__StorageChange"
spatial_unit = "gru"            # one GRU: the area-weighted mean of its HRUs
spatial_id   = 1

[[calibration.target]]
name         = "upstream_flow"
variable     = "streamflow"
spatial_unit = "reach"          # one reach of the mizuRoute network, by its segId
spatial_id   = 710289040
```

`spatial_unit` is `domain` (the default, with no `spatial_id`), `gru`, `hru` or `reach`. An id the
domain or the network does not hold is refused at start-up. The older `gru = 1`, `hru = 5` and
`reach = 2` keys are refused. A variable SUMMA holds once per GRU, like
`basin__StorageChange`, can be scored over a `gru` but not an `hru`, and a `reach` carries routed
`streamflow` only. Two targets naming the same variable over the same unit share one collected series.

Without mizuRoute, `streamflow` over a `gru` is that GRU's `averageRoutedRunoff` times its area, in
m3 s-1, so a gauge below a one-GRU domain can be scored with no river network. With mizuRoute running,
streamflow comes from the network only, and a `gru` streamflow target is refused: name the `reach`.

### Observations

Every target reads its observations the same way, from a NetCDF file shaped like the bundled streamflow
record: a `time` coordinate with CF units, and the named variable carrying its own units. Each time
stamps the **end** of the span the value covers, on the clock the forcing is on, as SUMMA stamps its own
time steps; the simulation is averaged over the span since the observation before it, so a monthly product, whose months are 28 to 31 days long, aligns like a daily
gauge record. `obs_units` overrides the units the file states.

### Comparing things that are not measured the way the model carries them

Some observations cannot be compared against a model variable as it stands. GRACE reports basin water
storage once a month, as a departure in millimetres from a multi-year mean; SUMMA carries the rate
storage is changing at, every time step. A target says what has to happen for the two to be
comparable:

```toml
[[calibration.target]]
name           = "grace_tws"
variable       = "basin__StorageChange"   # kg m-2 s-1, which is mm of water per second
spatial_unit   = "gru"
spatial_id     = 1
obs_file       = "gulkana_grace_tws.nc"
vname_obs      = "tws_obs"
accumulate     = true                     # integrate the rate into the storage itself
baseline_start = "2009-10-01"             # express both sides as departures from their mean
baseline_end   = "2009-12-31"             #   over the same months
metric         = "rmse"
```

- `accumulate` integrates a rate into the quantity the observations report. Integrating kg m-2 s-1
  over seconds leaves kg m-2, which is millimetres of water.
- `baseline_start`/`baseline_end` express **both** series as departures from their own mean over that
  period. Doing it to both sides is what removes the constant of integration an accumulated series
  carries, which is what makes an integrated rate comparable to a storage anomaly at all. Both means
  are taken after the series are aligned, over the same observation periods, so a gap in the
  observations leaves the same gap in the simulated mean. The baseline may lie outside the
  calibration period; only the calibration period is scored. (A `balance` target removes the
  baseline before it finds the extremes, as it did before.)

### Glacier mass balance

A glaciological mass balance is measured between the glacier's own seasonal extremes: winter from the
autumn minimum to the spring maximum, summer from that maximum to the next minimum, annual from
minimum to minimum. `balance` compares each observed balance with the same change in the simulated
storage, between the extremes the simulation itself has:

```toml
[[calibration.target]]
name       = "mass_balance"
variable     = "basin__GlacierMassChange"   # kg m-2 s-1 over the glacier area, not the basin's
spatial_unit = "gru"
spatial_id   = 1
obs_file   = "gulkana_mass_balance_seasonal.nc"
vname_obs  = "mb_obs"
accumulate = true                         # integrate into glacier storage, mm w.e.
balance    = "seasonal"                   # seasonal or annual
metric     = "rmse"
```

- `seasonal` scores the winter and summer balances of one file, in date order. At each observed date
  the simulated maximum and minimum within `balance_window` days (default 60) are found, and the one
  that turns inside the window - the maximum in spring, the minimum in autumn - ends the balance; it
  starts at the opposite extreme in the year before. A melt season that runs early or late is scored
  on its mass, not its dates.
- `annual` uses minima only: the minimum near the observed date less the minimum near a year earlier.
- A balance whose search reaches outside the simulation, or whose turning point is not clear, is left
  out, so the first year of a run scores nothing.
- A glacier basin always scores discharge with the mass balance or GRACE: discharge alone lets a wrong melt rate hide in
  storage. Score one of the mass balance and GRACE, not both: they measure the same storage, one
  over the glacier and one over a ~300 km mascon, and on Gulkana they pull the parameters apart.
- `basin__GlacierMassChange` is the glacier domains' total mass change over the glacier area, which is
  what a glacier-wide balance is per unit of.

### Low flows

Without wells, groundwater can still be calibrated on the low flows the aquifer sustains.
`low_flow` scores only the fraction of the record with the lowest observed flows:

```toml
[[calibration.target]]
name          = "low_flow"
variable      = "streamflow"
spatial_unit  = "reach"
spatial_id    = 9
obs_file      = "USGS_10343500_daily_flow.nc"
vname_obs     = "q_obs"
obs_transform = "log"
low_flow      = 0.3                        # the 30% of days with the lowest observed flow
metric        = "kge"
```

- The lowest fraction is taken from the aligned pairs, after any other step the target asks for, so a
  wet year contributes fewer days than a dry one.
- `flow_duration = true` sorts each series on its own before scoring, so the flow-duration curves are
  compared and timing drops out. With `low_flow` it scores the low end of each curve, its own lowest
  fraction, so the simulated low flows need not fall on the observed days.
- Score discharge as well: low flows alone say how the aquifer drains, not how much water reaches it.

## Parameters for one domain type

A parameter name sets that parameter in every domain of every HRU. `name@type` sets it only in the
domains of that type: `upland`, `glacCln1`, `glacCln2`, `glacDbr` or `wetland`. For example,
`"k_soil@upland" = { transformation = "log" }` calibrates the tundra soil and leaves the glacier debris at
its parameter-file value. It takes the bounds and default of the parameter it names. A name cannot be
calibrated both with and without a suffix in one configuration. Basin parameters have no domains and take
no suffix. `--param` on the command line accepts the same form.

## Parameters that must stay in order

Some parameters are only valid in order: SUMMA refuses a soil unless `theta_res <= critSoilWilting <=
critSoilTranspire <= theta_sat` and `theta_res <= fieldCapacity <= theta_sat`. An ordered chain says so,
and keeps adjacent members at least `gap_fraction` of the chain's whole range apart:

```toml
[[parameter_dependencies.ordered]]
parameters   = ["theta_res", "critSoilWilting", "critSoilTranspire", "theta_sat"]
gap_fraction = 0.025

[[parameter_dependencies.ordered]]
parameters   = ["theta_res", "fieldCapacity", "theta_sat"]
gap_fraction = 0.025
```

Only the members that are calibrated are searched; the rest keep their initialized values. A trial out
of order is drawn again (DDS and the random first sample) or bred again (NSGA-II), and the search bounds
stay as configured. A chain whose members are all fixed is checked once, when the calibration starts.
The order is checked on the whole field, so a layered or spatially varying parameter must be in order
in every layer and HRU. `sample_gaps` is no longer accepted.

## Searching for the trade-offs: `algorithm = "nsga2"`

DDS collapses the targets into a weighted sum and returns one parameter set, so when targets pull
against each other the weights have decided the answer before the search starts. NSGA-II (Deb et al.,
2002) searches on every target at once and keeps the **Pareto front**: the trials no other trial beats
on every target together. Choosing among them is left to whoever reads the output.

```toml
[calibration]
algorithm = "nsga2"      # default "dds"
n_samples = 400          # population_size x generations

[calibration.nsga2]
population_size = 20     # members kept each generation (default 100)
# crossover_probability = 0.9, crossover_eta = 20, mutation_eta = 20
# mutation_probability defaults to 1 / (number of calibrated parameters)
```

The first generation is random. Each later one breeds `population_size` offspring from the one before
- a crowded binary tournament picks the parents, simulated binary crossover recombines them and
polynomial mutation perturbs the children - and keeps the best `population_size` of parents and
offspring together. The operators work in the transformed search space, so a `log` parameter is
recombined on a log scale, and a child that breaks an ordered constraint is bred again. `n_samples` has
to be a whole number of generations, at least two. Target weights play no part; each target is
oriented by its metric. Both searches evaluate trials on the same worker pool.

An NSGA-II trials file carries, beside every trial's parameters and objectives:

| Variable | What it holds |
| --- | --- |
| `pareto_front(sample)` | 1 if no other trial is at least as good on every target and better on one |
| `birth_generation(sample)` | the generation that proposed the trial, 1 the random initial population |
| `population(member, generation)` | the sample index of each member kept after that generation |
| `population_rank(member, generation)` | its non-domination front, 1 the non-dominated |
| `population_crowding(member, generation)` | its crowding distance in that front, infinite at the extremes |

`objective:sense` lists `maximize` or `minimize` per target, which is what a reader needs to recompute
dominance.

## Repeating a run

The random seed is fixed (42, plus the run index less one), so a calibration repeated with the same
configuration draws the same numbers. NSGA-II repeats exactly, whatever the number of workers,
because it proposes a whole generation before any of it is evaluated. DDS proposes each trial from the
best result returned so far, so with more than one worker its trial sequence depends on the order the
workers finish in, and two runs part ways after the first few trials. A given parameter set always
scores the same. To repeat a DDS run exactly, run it with one worker (two ranks).

## Failed trials

A parameter set the model refuses (`paramCheck`) or fails on during the run (a balance check, a solver
failure) no longer ends the calibration. The trial is flagged in `trial_failed(sample)`, its objectives
are written as fill values, DDS never takes it as its best, and NSGA-II ranks it last on every target.
Any other error, such as a missing observation file, still stops the run.

Each failed trial is saved as a repro case in `<output_path>/failed_trials/`, named
`nsga2_g<generation>_s<sample>/` or `dds_s<sample>/`:

| File | What it holds |
| --- | --- |
| `trial.json` | the parameter values, the error with the GRU, time step and HRU it failed on, the worker, the source revision |
| `config.toml` | the calibration's configuration file |
| `initial_state.nc` | the spun-up state every trial starts from |
| `rerun.sh` | reruns the trial with the serial executable of the same build (override with `SUMMA_EXE`) |

`rerun.sh` writes `output/` and `rerun.log` beside itself, so the directory can be copied elsewhere and
debugged on its own. A run from a manifest is built from a template, so its `rerun.sh` only says so.

## The test cases' parameters

Every test case starts from the defaults in its `localParamInfo.txt` and `basinParamInfo.txt`:
its `trialParams.nc` holds only the HRU and GRU ids (and `latMoraineWidth` in `gulkana_wolverine/`,
which is physically distributed). Each searches one common set:

`k_soil`, `theta_sat`, `aquiferBaseflowExp`, `aquiferBaseflowRate`, `qSurfScale`, `summerLAI`,
`frozenPrecipMultip`, `Fcapil`, `tempCritRain`, `heightCanopyTop`, `heightCanopyBottom`,
`windReductionParam`, `vGn_n`, `routingGammaScale`, `routingGammaShape`

with `k_soil` and `aquiferBaseflowRate` on log scales, the canopy heights ordered, and `theta_sat`
in the two soil chains above (`test_calibration_bow_pareto.sh` searches `k_soil` as a spatial
multiplier instead). A glacier basin adds `glacierWindFactor`, `glacierTempReduction`,
`glacStor_kIce`, `glacStor_kSnow`, `glacStor_kFirn`, `debrisConc`, and the snow parameters
`k_snow`, `mw_exp`, `albedoDecayRate` and `albedoMax`, which set the shortwave the snow and firn
absorb and how fast the meltwater drains. `aquiferScaleFactor` is not searched: it enters only the
baseflow law, Q = `aquiferBaseflowRate`·(S/`aquiferScaleFactor`)^`aquiferBaseflowExp`, so any value of
it is a rescaling of the rate.

## `test_calibration_bow.sh`

A short, self-contained calibration on the Bow River at Banff (CAN_05BB001). Everything it needs
is already in the repository, under `utils/test/test_mizuroute/bow_real_data/`: lumped SUMMA
inputs and RDRS forcing for 2002-2017, the mizuRoute topology and lumped-to-HRU remapping, and
daily streamflow and GRACE observations. It calibrates 2004 after a 2003 spinup, inside the GRACE
record, so a storage target can be added to the same run:

```toml
[[calibration.target]]
name           = "grace_tws"
variable       = "basin__StorageChange"
obs_path       = ".../bow_real_data/observations/"
obs_file       = "CAN_05BB001_grace_tws.nc"
vname_obs      = "tws_obs"
accumulate     = true
baseline_start = "2004-01-01"
baseline_end   = "2004-12-31"
metric         = "rmse"
```

```bash
./test_calibration_bow.sh [n_samples] [n_ranks]     # defaults: 4 samples, 2 ranks
```

It writes a TOML configuration pointing at that data, runs a DDS search over the common parameters for
one simulated year after a year of spinup, and checks that finite, plausible objective values were
recorded for the trials.

The period and the sample count are deliberately tiny so the test finishes in minutes. It
exercises the machinery; it does **not** produce a calibrated parameter set. A real calibration
uses thousands of samples over several years — see `n_samples` in the generated config.

## `test_calibration_bow_pareto.sh`

The Bow 2004 calibration scored against two targets, daily discharge (KGE) and the GRACE storage
anomaly (RMSE), with the same budget spent twice: by NSGA-II on the two objectives and by DDS on their
weighted sum. It checks the NSGA-II trials file - finite objectives, a `pareto_front` that is exactly
the non-dominated trials, a population drawn only from parents and offspring - then prints both
fronts and their hypervolumes.

```bash
./test_calibration_bow_pareto.sh [population] [generations] [n_ranks]   # defaults: 8, 5, 5
```

It calibrates the common parameters.

## `test_calibration_gulkana_wolverine.sh` and `test_calibration_wolverine.sh`

Two tests on the `gulkana_wolverine/` domain: Gulkana and Wolverine glaciers as two GRUs, each draining to
its own mizuRoute reach, scored October 2016 to July 2018 after a spin-up from October 2015. They test
that a calibration runs, scores and ranks trials on several targets; with the tiny default budget they
calibrate nothing.

| Test | Targets |
| --- | --- |
| `test_calibration_gulkana_wolverine.sh` | discharge (KGE) at reaches 1 and 2, GRACE storage (RMSE) on GRUs 1 and 2 |
| `test_calibration_wolverine.sh` | Wolverine only: discharge (KGE) at reach 2, seasonal mass balance (RMSE) on GRU 2, a synthetic well (RMSE) at HRU 5 |

```bash
./test_calibration_gulkana_wolverine.sh [population] [generations] [n_ranks]   # defaults: 4, 3, 5
./test_calibration_wolverine.sh         [population] [generations] [n_ranks]
```

Each needs `bin/summa_sundials_mizuroute_opt.exe` and checks the trials file and the front the way
`test_calibration_bow_pareto.sh` does.

## Choosing the parameters to calibrate

List them in `[calibration.parameters]`, one entry per parameter. Everything in an entry is optional:

```toml
[calibration.parameters]
k_soil             = { lower = 1.0e-7, upper = 1.0e-4, transformation = "log" }
theta_sat          = {}                       # native bounds from the parameter files, no transformation
aquiferScaleFactor = { lower = 0.15 }         # own lower bound, native upper bound
```

A bound that is left out is taken from the SUMMA parameter files (`localParamInfo.txt`,
`basinParamInfo.txt`), or from the code defaults if they do not list it. The transformation
defaults to `none`. A bound set outside the native range is allowed but logs a warning.

The older keys are refused with an error rather than ignored: `param_list`,
`[calibration.parameter_transformations]`, `[calibration.parameter_bounds]` and an ordered chain's
`sample_gaps`. Put bounds and transformations in the `[calibration.parameters]` entries instead.

### Keeping a parameter's spatial pattern: multipliers and ratios

A `[calibration.parameters]` entry sets one value everywhere. Two other tables search a factor instead,
and keep whatever pattern the parameter has across HRUs and layers. Both need explicit `lower` and
`upper`, since they bound the factor, not the parameter:

```toml
[calibration.spatial_multipliers]
k_soil = { lower = 0.5, upper = 2.0, transformation = "log" }   # every HRU and layer times one factor

[calibration.parameter_ratios]
critSoilTranspire = { lower = 0.5, upper = 0.95, reference_reduction = "min" }
critSoilWilting   = { lower = 0.2, upper = 0.9 }

[[parameter_dependencies.parameter_ratio]]
reference = "theta_sat"
dependent = "critSoilTranspire"

[[parameter_dependencies.parameter_ratio]]
reference = "critSoilTranspire"
dependent = "critSoilWilting"
```

A spatial multiplier scales the parameter's initialized field. A ratio sets the dependent to the ratio
times its reference, layer by layer, after the reference's own multiplier or ratio has been applied, so
ratios can be chained; a cycle is refused. The reference and dependent must have the same layers unless
`reference_reduction = "min"`, which sets a scalar dependent from the smallest reference value in each
HRU (never across HRUs). Every trial starts again from the initialized fields, so nothing accumulates
between trials. A ratio below one keeps the dependent below its reference, but not above a third
parameter such as `theta_res`, so keep the ordered chains for that. A parameter can be in only one of
the three tables.

## `multi_case_example/` -- multi-case calibration

`--manifest <file>` calibrates many basins in one job, from a manifest listing the cases and a
per-case configuration template that the manifest expands.

The test dataset for this is built by `make_stub_century.bash`, which assembles the directory
layout the template expects from the one domain bundled in this repository, the Bow at Banff.
The common settings are the committed `settings/` directory, the same ones the full
experiment uses. Files are symlinked, so a three-case dataset costs about 128 KB:

```bash
cd multi_case_example
./make_stub_century.bash                  # defaults: stub_century/, 3 cases, 1 at a time
OPENBLAS_NUM_THREADS=1 mpirun -np 2 ../../../../bin/summa_sundials_mizuroute_opt.exe \
       --manifest stub_century/stub_manifest.toml --home $PWD/stub_century
```

Arguments are `[root] [n_cases] [cases_per_node]`. Each case group needs at least two ranks --
one coordinates the search, the rest evaluate samples -- and the groups have to divide the node's
ranks evenly. If the rank count does not fit, the driver warns and reduces `cases_per_node` rather
than refusing to start, so `-np` equal to `2 * cases_per_node` gets the cases you asked for and
anything else still runs. The script prints a matching command when it finishes.

Every case is the same basin under a different name, so the calibrated values are not meaningful.
What it exercises is the part with no other coverage: reading the manifest, expanding the template
per case, dispatching cases dynamically to case groups, and writing per-case output. With more
cases than groups (e.g. `./make_stub_century.bash "" 3 2` and `-np 4`), a group that finishes
early claims the next case. `--persistent-output <dir>` copies each case's calibration file there
when it completes. Two real bugs in the
multi-case path were found this way, both fixed -- calibration structures were not released
between cases, so the second case failed to allocate, and the template's `work_path` lacked a
trailing slash, so output landed beside the work directory rather than in it.

To run it on a larger dataset, pass its root with `--home` (or set `home_path` in the template)
and list its cases in the manifest; the layout is the same. The template is found beside the
manifest unless `template_path` is given, and the common settings are read from
`<home>/models/summa/utils/test/test_calibration/settings/`.

| File | What it is |
| --- | --- |
| `make_stub_century.bash` | builds the stub dataset, and the manifest and template that drive it |
| `manifest_century.toml` | the full manifest of the Century basins; the stub manifest is derived from it |
| `summa_config_template.toml` | the per-case configuration template the manifest expands |
| `summa_config_CAN_05BB001.toml` | a single filled-in case, useful for seeing what the template produces |

`settings/` holds the common SUMMA settings the template names, shared by every case. The
full calibration needs the Century dataset, which is not in this repository; how it was
run on Fir is in `utils/hpc/fir/README.md`.
