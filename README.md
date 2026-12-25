# Flying Base Station Optimization with Genetic Algorithms

MATLAB and Python code that decides where to place flying base stations (FBSs), how much power they use, and which
carriers the ground (macro) base stations switch on, so that as many users as possible are connected for the power spent.
Signal levels come from the [QuaDRiGa](https://quadriga-channel-model.de/) channel model.

**Contents:** [What you can run](#what-you-can-run) · [Setup](#setup) · [Test your setup](#test-your-setup) ·
[Run the GA](#run-the-ga) · [Re-run the analyses](#re-run-the-analyses) · [Change the setup](#change-the-setup) ·
[How it works](#how-it-works) · [Troubleshooting](#troubleshooting) · [File guide](#file-guide)

## What you can run

| Goal | Start with | Needs |
|---|---|---|
| Try one optimization and see the plots | `optimize_base_station_ga.m` | MATLAB, QuaDRiGa |
| Run one configuration, save it, and re-check it later | `ga_experiment.m` | MATLAB, QuaDRiGa |
| Run a batch: several scenarios, settings or seeds | `ga_study.m` and the `ga_*` study scripts | MATLAB, QuaDRiGa |
| Compare GA hyperparameters, with plots | `ga_performance_harness.m`, then `ga_postanalysis.m` | MATLAB, QuaDRiGa |
| Find the true optimum by trying every grid point | `ga_exhaustive_1fbs1mbs.m`, `ga_exhaustive_1fbs2mbs.m` | MATLAB, QuaDRiGa, many hours |
| Compare GAs with the true optimum | `e1`, `e2`, `e3_e4` Python scripts | Python, exhaustive results |

## Setup

### 1. MATLAB

- MATLAB R2021a or newer.
- **Statistics and Machine Learning Toolbox**, for the exhaustive searches and for the box plots in
  `optimize_base_station_ga.m` and `ga_postanalysis.m`.
- **Parallel Computing Toolbox**, needed by the exhaustive searches. The GA also uses it if a
  parallel pool is open: MATLAB may open one by itself, otherwise run `parpool` first.

### 2. QuaDRiGa

Download QuaDRiGa from its website and note the path of its `quadriga_src` folder. Then, at the start of each MATLAB session:

```matlab
cd('/path/to/genetic-algorithm-optimization')
setenv('GA_QUADRIGA_PATH', '/path/to/quadriga_src')
addpath(getenv('GA_QUADRIGA_PATH'))
```

`ga_experiment`, `ga_study` and the exhaustive searches find QuaDRiGa from `GA_QUADRIGA_PATH`, or in
`~/Documents/MATLAB/quadriga_src` if it is not set. `optimize_base_station_ga.m` and `ga_performance_harness.m` do not
look for it, so they need the `addpath` line.

### 3. Python (only for the `e1` to `e4` and `de_reference` scripts)

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements-letter.txt
```

### 4. Choose the building loss

An optional 23 dB loss, for users inside buildings, can be taken off every received signal. It is **off by default** and
changes the results a lot, so decide before you run anything.

| Where | How to turn it on |
|---|---|
| One MATLAB session | `setenv('GA_BUILDING_LOSS', 'on')` |
| One terminal (Python, `matlab -batch`) | `export GA_BUILDING_LOSS=on` |
| Always | set `"enabled": true` in `building_loss.json` |

`off` works the same way, and the environment variable wins over the file. The exhaustive searches and the Python scripts
write results with the loss to folders ending in `_loss23db`. `ga_runs/` and `ga_studies/` made in MATLAB have no such
ending: each run records its loss as `buildingLossDb` in `experiment_config.json`.

## Test your setup

There is no automated test suite. These checks go from quick to thorough.

**1. QuaDRiGa is found.** This should print a layout object, not an error:

```matlab
setup_antenna(2e9)
```

**2. A tiny GA run works, and gives the same answer when it is re-checked.**

```matlab
exp = ga_experiment.makeConfig('1-1-1', 'populationSize', 4, ...
    'initialPopulationSize', 4, 'numGenerations', 2, 'notify', false);
runDir = ga_experiment.train(exp);
[bestInd, bestFit, info] = ga_experiment.test('latest');

saved = jsondecode(fileread(fullfile(runDir, 'experiment_config.json')));
assert(info.numUsers == saved.metrics.numConnectedUsers)
```

`test` rebuilds the network from the saved settings and scores the saved solution again, so the user counts must match.
The first run also computes the macro signal maps; later runs reuse them. A run this small only shows that the code
works. It says nothing about how good the GA is.

**3. A study script lists the right runs, without running them.** All six study scripts below accept this:

```matlab
dryRun = true; ga_pop_sweep
clear dryRun      % otherwise the next study script is a dry run too
```

**4. The exhaustive search works on a coarse grid.** Do this in a separate copy of the repository, because a coarse run
writes to the same result folder as a full one and would overwrite it. Set `SMOKE_TEST = true` near the top of
`ga_exhaustive_1fbs1mbs.m`, run it, and look for two things:

- The log says `[validate] PASS`, meaning the fast evaluator agrees with the one the GA uses.
- In `results.csv`, the row with `power_status` 0 and `mbs_capacity` 0 (macro only) has 1000 connected users without the
  building loss, or 666 with it.

**5. The Python scripts work.** In the same copy, and with the same building loss setting, use the coarse table from check 4:

```bash
python e3_e4_ga_comparison.py run --exp e3 --seeds 1
python e3_e4_ga_comparison.py analyze --exp e3
```

After a full search of the two-macro network, `python -m letterexp.validate_worldb .` compares the Python evaluator with
the MATLAB table. Its last line must say `power law: dbm | exact match: True`.

## Run the GA

### One run with plots

```matlab
optimize_base_station_ga
```

Settings are at the top of the script and in its `params` struct. As shipped it places 2 FBSs in a 4 km x 3 km area with
2 macros and a set of femtocells, and shows plots without saving a log. Useful edits:

- `extraBs = [];` instead of the `femto_configs(...)` line removes the femtocells.
- `runMoga = true` runs the multi-objective GA (users against power) instead.
- `enableLogging`, `true` writes a CSV to `logs/`.

The script clears the workspace when it starts, so change values in the file, not before running it.

### One run that is saved

`ga_experiment` names each setup with a code, `X-Y-Z`:

| Part | Meaning | Values |
|---|---|---|
| X | Number of FBSs | 1 or 2 |
| Y | Network | 1: one macro, 2 km x 1.5 km. 2: two macros, 4 km x 3 km |
| Z | Power penalty `gamma` | 1: 0 (power is free). 2: 0.1 |

Any other setting can be changed by name:

```matlab
exp = ga_experiment.makeConfig('1-2-1', ...
    'gamma', 0.3, ...
    'numGenerations', 20, ...
    'gaControlsMbsCapacity', true, ...    % let the GA switch the macros' second carrier
    'randomizeGA', true, 'gaSeed', 7);
runDir = ga_experiment.train(exp);

ga_experiment.listRuns()                  % table of all saved runs
ga_experiment.test('latest')              % or a folder name from ga_runs/
```

`help ga_experiment` lists every setting and its default. Each run gets its own folder in `ga_runs/`:

| File | Content |
|---|---|
| `experiment_config.json` | All settings, the building loss, the best fitness and the user counts |
| `best_individual.csv` | The best solution, in the order given under [How it works](#how-it-works) |
| `history.csv` | Best, average and spread of the fitness in each generation |
| `trajectory.csv` | The best solution of each generation |
| `user_table.csv` | Position, signal levels and connection of each user for the best solution |

Each run also adds a line to `ga_training_log_mw.csv`.

### Repeatable and independent runs

The user positions are always the same. Only the GA's own randomness changes:

| Settings | Effect |
|---|---|
| Default (`randomizeGA` false) | Fixed seed: every run gives the same result |
| `randomizeGA` true, `gaSeed` a number | Repeatable run; a different seed gives an independent run |
| `randomizeGA` true, `gaSeed` `[]` | A new random run every time |

To report averages, use `randomizeGA` true with a list of seeds. Repeating the default gives copies of one run.

## Re-run the analyses

### Batches of GA runs (studies)

`ga_study` runs every combination of the codes and settings you give it:

```matlab
study = ga_study.makeStudy('gamma_sweep', ...
    'codes', {'1-1-1', '1-2-1'}, ...
    'overrides', struct('gamma', [0 0.1 0.2], 'gaSeed', 1:3, 'randomizeGA', true));
ga_study.run(study);                      % 2 x 3 x 3 = 18 runs

T = ga_study.aggregate('gamma_sweep');    % results of the latest study with this name
ga_study.listStudies()                    % progress of all studies
```

A study with more than 20 runs stops with an error unless you add `'force', true`. Results go to
`ga_studies/<name>_<date>_<time>/`: `runs.csv` has one row per run, and `log.txt` and `status.json` show progress.
A failed run is noted in the `error` column and the study carries on.

These studies are ready to run:

| Script | Question | Runs |
|---|---|---|
| `ga_robustness.m` | How much do results vary between random runs? | 124 |
| `ga_pop_sweep.m` | How large should the population be? | 240 |
| `ga_gens_extension.m` | Does the GA still improve after 25 generations? | 40 |
| `ga_ablation_capacity.m` | Does it help to let the GA switch the macros' second carrier? | 160 |
| `ga_macro_capacity_sweep.m` | At which power penalty do the second carriers switch off? | 300 |
| `ga_macro_capacity_sweep_zoom.m` | The same, with more points around the switch-off | 240 |

Preview with `dryRun = true` first. The scenarios, seeds and, in the first four, a `variant` are set at the top of each
script. From a terminal:

```bash
matlab -batch "dryRun = true; ga_robustness"
matlab -batch "ga_robustness"
```

### GA hyperparameters

```matlab
ga_performance_harness                        % writes ga_perf_results/<date>_<time>/
ga_postanalysis('ga_perf_results/<date>_<time>')   % figures and a ranking of the settings
```

As shipped the harness does 144 runs: 48 combinations, 3 times each. For a first try, set `runMode = 'quick'`,
`nTrials = 1` and shorten the lists under "Configuration Grid". A failed run does not stop it, so check the `status`
column in `summary.csv`. Compare settings by user counts, not by fitness, when their fitness weights differ.

`ga_hyperparameter_loop.m` is a fragment, not a complete script: it expects the network and `params` to be in the
workspace already.

### Exhaustive search

These scripts try every FBS position, height and power on a grid, with each carrier on or off, for one FBS:

```bash
matlab -batch ga_exhaustive_1fbs1mbs      # one macro
matlab -batch ga_exhaustive_1fbs2mbs      # two macros
```

The first full run takes many hours, because QuaDRiGa computes one map per position and height. Maps are saved in
`cache_exhaustive/` after each height. If a run stops, start it again and it continues after the last finished height.
Later runs, including runs with a different building loss, reuse the maps and are much faster.

Results go to `ga_exhaustive_results_typical_dbm_mw/` and `ga_exhaustive_results_1fbs2mbs_typical_dbm_mw/`:

- `results.csv`: every configuration, with its user counts, power and fitness for several values of `gamma`
- `ranked_by_connected.csv`, `ranked_by_fitness_g0.csv`: the best configurations
- `figures/`: heatmaps of connected users for each height

### Comparison with the true optimum (Python)

These scripts read the exhaustive results, so run both full searches first, with the same building loss setting. They need no
MATLAB, and write to `ga_studies/`.

| Command | What it does |
|---|---|
| `python e1_hull_thresholds.py` | Power penalties at which the FBS and the carriers should switch off |
| `python e2_sequential_baselines.py` | Deciding everything together, against one step at a time |
| `python e3_e4_ga_comparison.py run --exp e3`, then `analyze --exp e3` | GAs against the optimum, one macro |
| `python e3_e4_ga_comparison.py run --exp e4`, then `analyze --exp e4` | The same with two macros, for one and two FBSs |
| `python de_reference_2fbs.py run`, then `analyze` | Checks the two-FBS reference with another optimizer; run after `e4` |

`e3_e4` and `de_reference_2fbs.py` accept `--workers` for the number of parallel processes. `e3_e4` skips finished runs when
it is started again. **If you change the code or the exhaustive results, delete or rename its output folder first**, or old
runs are mixed with new ones.

As an example, [LETTER_EXPERIMENTS.md](LETTER_EXPERIMENTS.md) gives the exact settings used for one publication.

## Change the setup

| To change | Edit |
|---|---|
| Area, number and position of macros | `scenarios` in `ga_experiment.m`: add a new `case` |
| Carrier frequencies | `band_frequencies.m` (the harness sets its own) |
| Antenna | `setup_antenna.m` |
| Macro power, SINR threshold, number of users | By name in `makeConfig`: `mbsPower`, `sinrThreshold`, `maxUsers` |
| FBS power and height limits | `bounds` in `train` in `ga_experiment.m`, and in the script you run |
| Fitness weights | By name in `makeConfig`: `beta`, `gamma`, `fbsWeight`, `fbsExponent` |
| Femtocells | `exp.extraBs = femto_configs('hotspot_clusters_v1', 'expCode', exp.code)`; `help femto_configs` explains the options |
| Grid of the exhaustive search | `STEP_XY`, `Z_VALS`, `POWER_VALS` at the top of each script |

Two things to know:

- **The exhaustive searches keep their own copy of the network settings**, and the Python code has the powers in
  `letterexp/tables.py` and the two-macro grid in `letterexp/worldb.py`. Change them together, or the results won't be comparable.
- **Saved FBS maps don't notice every change.** Macro maps are recomputed when their settings change. The names of the
  FBS maps in `cache_exhaustive/` record only the grid, reference power and number of users, so move that folder away if you
  change the antenna, frequencies or channel scenario.

## How it works

**A solution** is a row of numbers: six per FBS, then one per macro. Its length is `6 * numBS + numMbs`, plus one unused value per femtocell.

| Value | Range |
|---|---|
| `x`, `y` position | Inside the area, in m |
| Height | 20 to 150 m |
| Transmit power | 30 to 33.5 dBm |
| On or off | 0 or 1 |
| Band | 0 or 1; held at 0 (coverage band) unless `gaControlsFbsBand` is true |
| Per macro: second (capacity) carrier on or off | 0 or 1; held at 0 unless `gaControlsMbsCapacity` is true |

**Scoring.** `SINREvaluation.m` finds each user's strongest signal against interference on the same band. A user is connected at a
SINR of 5 dB or more. `evaluatePopulation.m` turns this into a fitness, which the GA maximizes:

```
fitness = (1 - fbsWeight) * (users / maxUsers)^beta * (1 - power / maxPower)^gamma
          + fbsWeight * (FBS users / connected users)^fbsExponent
```

- `gamma = 0` ignores power. A larger `gamma` makes power more costly.
- `fbsWeight` rewards serving users from FBSs. Set it to 0, with `beta` 1 and `gamma` 0, to maximize connected users only.
- `targetIdx = 2` maximizes the users' total spectral efficiency instead.

**Power.** All transmit powers are in dBm: 43 per macro carrier, 30 to 33.5 per FBS, 20 or 24 per femtocell. The cost adds
them in mW, and counts active FBSs and second macro carriers. The macros' first carrier is always on and isn't counted.
Always convert with `dbm_to_mw.m` before adding powers.

**One GA run** (`optimizeBaseStation.m`) creates random solutions, then repeats selection, crossover, mutation and scoring for
`numGenerations`. The macro maps are computed once, but each new FBS position needs its own QuaDRiGa map. Run time
therefore grows with population x generations x number of FBSs.

## Troubleshooting

| Problem | Fix |
|---|---|
| `Unrecognized function or variable 'qd_simulation_parameters'` | QuaDRiGa isn't on the path: see [Setup](#2-quadriga) |
| All users are connected and the FBS makes no difference | Expected with one macro and no building loss; turn the loss on |
| `Run used ... building loss, current setting is ...` | Set `GA_BUILDING_LOSS` as it was for the saved run |
| Repeated runs give identical results | Set `randomizeGA` to true and vary `gaSeed` |
| `expects ... decision vars` | `bounds` needs 6 rows per FBS plus 1 per macro and femtocell |
| `Study ... expands to ... runs` | Add `'force', true` to `makeStudy` |
| A study script only prints its plan | `dryRun` is still true in the workspace: `clear dryRun` |
| `expected 4 world-B MBS maps` in Python | Run the full `ga_exhaustive_1fbs2mbs.m` first |
| A Python script can't find `results.csv` | Use the same `GA_BUILDING_LOSS` setting as in the exhaustive search |

## File guide

| Files | Role |
|---|---|
| `optimizeBaseStation.m`, `optimizeBaseStationMoga.m` | Single-objective and multi-objective GA |
| `initializePopulation_uniform.m`, `selectParents.m`, `crossover_blend.m`, `mutate.m` | GA steps |
| `evaluatePopulation.m`, `SINREvaluation.m` | Fitness, and signal quality per user |
| `precompute_mbs_power_maps.m` | Computes and saves the macro signal maps in `cache_mbs_maps/` |
| `pack_mbs_params.m`, `append_fixed_bs.m`, `generate_hex_sites.m`, `femto_configs.m` | Build the network |
| `band_frequencies.m`, `setup_antenna.m`, `dbm_to_mw.m`, `building_loss_db.m` | Shared settings and conversions |
| `ga_convergence_diagnostics.m`, `plot_network_universe.m`, `format_ga_summary.m` | Analysis, plots and summaries |
| `notify_results.m` | Optional phone or email message when a run ends; copy `.notify_local.example.json` to `.notify_local.json` to set it up |
| `letterexp/` | Python GAs, cost and evaluators used by the `e1` to `e4` scripts |

Result and map folders are ignored by git because they are large.

Older scripts, kept for reference: `test.m`, `exhaustive.m` and `SINREvaluation_noCache.m` for early single checks, and `train_ppo.py`
with its notebooks for a reinforcement learning experiment. They are not maintained with the GA code, and `test.m` and `train_ppo.py`
still use old power values.
