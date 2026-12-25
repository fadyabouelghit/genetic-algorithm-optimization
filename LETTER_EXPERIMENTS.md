# Letter experiments

Ground truth comes from two exhaustive searches in MATLAB. The Python scripts then compute the
thresholds, the sequential baselines and the GA comparison from those tables.

| Network | Area | Macros | Exhaustive search | Result folder |
|---|---|---|---|---|
| A | 2 km x 1.5 km | 1 | `ga_exhaustive_1fbs1mbs.m` | `ga_exhaustive_results_typical_dbm_mw` |
| B | 4 km x 3 km | 2 | `ga_exhaustive_1fbs2mbs.m` | `ga_exhaustive_results_1fbs2mbs_typical_dbm_mw` |

Powers are in dBm (macro 43 per carrier, FBS 30 to 33.5) and the cost adds them in mW.

## The building loss must be turned on

The letter's results use a 23 dB building loss for indoor users. It is **off by default**, so set
`GA_BUILDING_LOSS=on` for every step below. Results with the loss go to folders ending in `_loss23db`,
so the two cases never overwrite each other.

## How to run

```bash
pip install -r requirements-letter.txt
export GA_BUILDING_LOSS=on
export GA_QUADRIGA_PATH=/path/to/quadriga_src

# 1. Exhaustive tables. The first run simulates all FBS maps in QuaDRiGa and takes many hours.
#    The maps are kept in cache_exhaustive/ and reused.
matlab -batch ga_exhaustive_1fbs1mbs
matlab -batch ga_exhaustive_1fbs2mbs

# 2. Check that the Python evaluator matches the MATLAB table for network B.
#    The last line must read "power law: dbm | exact match: True".
python -m letterexp.validate_worldb .

# 3. Thresholds, sequential baselines, GA comparison
python e1_hull_thresholds.py
python e2_sequential_baselines.py
python e3_e4_ga_comparison.py run --exp e3 && python e3_e4_ga_comparison.py analyze --exp e3
python e3_e4_ga_comparison.py run --exp e4 && python e3_e4_ga_comparison.py analyze --exp e4
```

The tables and maps are too large for this repository. Python outputs go to `ga_studies/`.

| Exp | Script | What it does |
|---|---|---|
| E1 | `e1_hull_thresholds.py` | Penalty values at which the FBS and the capacity carrier switch off, from the convex hull |
| E2 | `e2_sequential_baselines.py` | Joint optimization against place-then-activate and carrier-first |
| E3 | `e3_e4_ga_comparison.py --exp e3` | Network A: the GAs against the exhaustive optimum |
| E4 | `e3_e4_ga_comparison.py --exp e4` | Network B: the same with one FBS, and a two-FBS case |

Support code in `letterexp/`: `ga.py` (the GAs), `problems.py` (cost and search problems), `tables.py`
(exhaustive tables as arrays), `worldb.py` (network B evaluator from saved maps), `validate_worldb.py`
(the check in step 2) and `building_loss.py`.

## GA arms

All use population 15, size-3 tournament, elitism 1, BLX-0.5 (pc 0.3) and mutation pm 0.8, sigma 0.2 x range.
Budget is counted in channel maps, meaning FBS positions evaluated.

- `std`: full-encoding GA, a port of the MATLAB GA (20 generations).
- `std10`: the same with 200 generations (10x budget).
- `pos`: position-only GA. FBS power, FBS on/off and the carrier pattern are chosen exactly per position,
  which needs no extra maps because received power scales with transmit power.
- `pos+`: `pos` with a tie-break for equal-cost individuals. **Not used in the letter.**

Positions are snapped to the exhaustive grid, so the exhaustive optimum is the true optimum of the
space that the GAs search.

## Not part of the letter

- **Two FBSs** (scenario `B2` in E4). No exhaustive table exists for it, so gaps are relative to the best
  configuration found, not to a proven optimum.
- **`de_reference_2fbs.py`**: checks that two-FBS reference with a different optimizer (differential
  evolution). Run it after E4: `python de_reference_2fbs.py run`, then `analyze`.
- **MATLAB GA sweep** (`ga_macro_capacity_sweep.m`, through `ga_study.m` and `ga_experiment.m`): E1 can compare
  its switch-off points with the thresholds, using `--sweep "ga_studies/<name>_*/runs.csv"`. Use only sweeps
  run with the same powers, cost and building loss.
