"""Differential-evolution reference check for the 2-FBS case of world B (E4, scenario B2).

Uses this repo's world-B evaluator, so it scores exactly what E4 scores.

    python de_reference_2fbs.py run       [--modes pos full] [--seeds 0 1 2] [--deltas ...]
                                          [--maxiter 200] [--workers 4]
    python de_reference_2fbs.py analyze

Modes
  pos   DE over FBS positions only (x, y, z per FBS: 6 genes). Power level, FBS on/off and
        both carrier bits are set exactly per position by ProblemB.eval_pos, as in the
        position-only GA. This is the reference check.
  full  DE over the full standard-GA chromosome (x, y, z, power, on per FBS, then one gene
        per carrier: 12 genes). On/off and carrier genes are continuous in [0, 1] and count
        as on at >= 0.5, exactly as ProblemB.eval_std reads them. Optional ablation: does DE
        with the binary decisions inside the chromosome show the standard GA's early FBS-off
        error?

Genes are snapped to the exhaustive grid inside ProblemB (40 m in x and y, z in
{20, 30, 50, 80} m, 8 power levels), so DE searches the same space as the GAs. Channel maps
come from the cache, so evaluations here cost no new maps: this is a reference check, not a
budget-matched competitor of the GAs.

Optimizer: scipy differential_evolution, strategy best1bin,
popsize 15 (times the number of genes), mutation dithered in [0.5, 1], recombination 0.7,
Latin hypercube start, tol 1e-7, no polishing, immediate updating.

Outputs in ga_studies/de_reference_2fbs_typical_dbm_mw[_loss23db]/:
  runs.jsonl    one line per (mode, delta, seed); re-running skips finished runs
  summary.csv   best DE result per (mode, delta) against the E4 B2 reference
  summary.md    the same, plus the E4 B2 gaps and correct decisions recomputed with the
                reference raised wherever DE beats it
"""
import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
from scipy.optimize import differential_evolution

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from letterexp.building_loss import suffix  # noqa: E402
from letterexp.problems import ProblemB, cost  # noqa: E402
from letterexp.worldb import WorldB, X_VALS, Y_VALS, Z_VALS, P_VALS, NX  # noqa: E402

DELTAS = [0.0, 0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.20, 0.30, 0.50, 0.80, 1.00, 1.20]  # = E4
OUT = os.path.join(HERE, "ga_studies", "de_reference_2fbs_typical_dbm_mw" + suffix())
E4_RUNS = os.path.join(HERE, "ga_studies", "e4_scale_world_b_typical_dbm_mw" + suffix(), "runs.jsonl")
NF = 2
DE_KW = dict(strategy="best1bin", popsize=15, mutation=(0.5, 1.0), recombination=0.7,
             init="latinhypercube", tol=1e-7, polish=False, updating="immediate")

_P = {}


def _init():
    wb = WorldB(HERE)
    wb.set_power_law("dbm")                  # as in e3_e4_ga_comparison._init
    _P["B2"] = ProblemB(wb, NF)


# ----------------------------------------------------------------------------- search
def bounds(mode):
    B = _P["B2"].bounds                      # rows: x, y, z, power
    if mode == "pos":
        return [tuple(B[g]) for _ in range(NF) for g in range(3)]
    per_fbs = [tuple(B[g]) for g in range(4)] + [(0.0, 1.0)]
    return per_fbs * NF + [(0.0, 1.0)] * 2


def objective(mode, delta):
    """J of a genome, plus the memo of distinct snapped layouts (pos mode only)."""
    P = _P["B2"]
    memo = {}
    if mode == "pos":
        def J(x):
            b = x.reshape(NF, 3)
            key = tuple(sorted(zip(WorldB.cell(b[:, 0], b[:, 1]).tolist(),
                                   WorldB.zidx(b[:, 2]).tolist())))   # FBS order does not matter
            if key not in memo:
                memo[key] = float(P.eval_pos(x[None, :], delta)["J"][0])
            return memo[key]
    else:
        def J(x):
            r = P.eval_std(x[None, :])
            return float(cost(r["users"], r["power"], P.p_n, delta)[0])
    return J, memo


def decode(mode, x, delta):
    """Score and decisions of the final genome, and its snapped layout."""
    P = _P["B2"]
    if mode == "pos":
        r = P.eval_pos(x[None, :], delta)
        blk = x.reshape(NF, 3)
    else:
        r = P.eval_std(x[None, :])
        r["J"] = cost(r["users"], r["power"], P.p_n, delta)
        blk = x[:5 * NF].reshape(NF, 5)
    g = WorldB.cell(blk[:, 0], blk[:, 1])
    zi = WorldB.zidx(blk[:, 2])
    layout = []
    for f in range(NF):
        e = dict(x=float(X_VALS[g[f] % NX]), y=float(Y_VALS[g[f] // NX]), z=float(Z_VALS[zi[f]]))
        if mode == "full":
            e.update(p=float(P_VALS[np.abs(blk[f, 3] - P_VALS).argmin()]), on=bool(blk[f, 4] >= 0.5))
        layout.append(e)
    out = {k: np.asarray(r[k]).ravel()[0].item() for k in ("J", "users", "power", "n_fbs_on", "pattern", "fbs_power")}
    out["layout"] = layout
    return out


def _task(t):
    mode, delta, seed, maxiter = t
    J, memo = objective(mode, delta)
    t0 = time.time()
    r = differential_evolution(lambda x: -J(x), bounds(mode), seed=seed, maxiter=maxiter, **DE_KW)
    d = decode(mode, r.x, delta)
    assert abs(d["J"] + r.fun) < 1e-9, "decoded J differs from the DE objective"
    return dict(mode=mode, delta=delta, seed=seed, maxiter=maxiter, **d,
                genome=[round(float(v), 3) for v in r.x], evals=int(r.nfev), generations=int(r.nit),
                converged=bool(r.success), distinct_layouts=len(memo) if mode == "pos" else None,
                seconds=round(time.time() - t0, 1))


def cmd_run(a):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "runs.jsonl")
    done = set()
    if os.path.exists(path):
        for line in open(path):
            d = json.loads(line)
            done.add((d["mode"], round(d["delta"], 6), d["seed"], d["maxiter"]))
    deltas = a.deltas or DELTAS
    tasks = [(m, d, s, a.maxiter) for m in a.modes for d in deltas for s in a.seeds
             if (m, round(d, 6), s, a.maxiter) not in done]
    print(f"{len(done)} done, {len(tasks)} to run, {a.workers} workers", flush=True)
    if not tasks:
        return
    with Pool(a.workers, initializer=_init) as pool, open(path, "a") as f:
        for i, row in enumerate(pool.imap_unordered(_task, tasks), 1):
            f.write(json.dumps(row) + "\n")
            f.flush()
            print(f"[{i}/{len(tasks)}] {row['mode']} delta={row['delta']:.2f} seed={row['seed']} "
                  f"J={row['J']:.4f} users={row['users']} fbs_on={row['n_fbs_on']} carriers={row['pattern']} "
                  f"gens={row['generations']} {row['seconds']}s", flush=True)
    print("finished; now run: python de_reference_2fbs.py analyze", flush=True)


# ----------------------------------------------------------------------------- analysis
def _md(rows, cols, fmt):
    L = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in rows:
        L.append("| " + " | ".join(fmt.get(c, "{}").format(r[c]) for c in cols) + " |")
    return L


def cmd_analyze(a):
    import pandas as pd
    from e3_e4_ga_comparison import references

    de = pd.read_json(os.path.join(OUT, "runs.jsonl"), lines=True)
    de["delta"] = de["delta"].round(6)
    e4 = pd.read_json(E4_RUNS, lines=True)
    e4["delta"] = e4["delta"].round(6)
    e4 = e4.drop_duplicates(["scenario", "arm", "delta", "seed"], keep="last")   # as in E4 analyze
    ref = references("e4", e4)

    rows = []
    for (mode, d), g in de.groupby(["mode", "delta"]):
        R = ref[("B2", d)]
        b = g.loc[g.J.idxmax()]
        diff = float(b.J - R["J"])
        rows.append(dict(mode=mode, delta=d, seeds=len(g), de_best_J=float(b.J), de_mean_J=float(g.J.mean()),
                         de_best_seed=int(b.seed), de_users=int(b.users), de_n_fbs_on=int(b.n_fbs_on),
                         de_pattern=int(b.pattern), ref_J=R["J"], ref_users=R["users"],
                         ref_n_fbs_on=R["n_fbs_on"], ref_pattern=R["pattern"], ref_source=R["source"],
                         diff=diff, diff_pct=100 * diff / R["J"] if R["J"] else np.nan,
                         seeds_at_or_above_ref=int((g.J >= R["J"] - 1e-12).sum()),
                         same_decision=(int(b.n_fbs_on) == R["n_fbs_on"] and int(b.pattern) == R["pattern"]),
                         de_beats_ref=diff > 1e-12, mean_generations=float(g.generations.mean())))
    S = pd.DataFrame(rows).sort_values(["mode", "delta"])
    S.to_csv(os.path.join(OUT, "summary.csv"), index=False)

    # E4 B2 gaps and correct decisions: old reference vs reference raised by DE (pos and full pooled)
    new_ref = {}
    for d in sorted(e4.delta.unique()):
        R = dict(ref[("B2", d)])
        g = de[de.delta == d]
        if len(g) and g.J.max() > R["J"] + 1e-12:
            b = g.loc[g.J.idxmax()]
            R = dict(J=float(b.J), n_fbs_on=int(b.n_fbs_on), pattern=int(b.pattern),
                     source=f"DE {b['mode']}, seed {int(b.seed)}")
        new_ref[d] = R
    b2 = e4[e4.scenario == "B2"].copy()
    covered = set(de.delta.unique())
    b2 = b2[b2.delta.isin(covered)]
    pooled = []
    for arm, g in b2.groupby("arm"):
        row = dict(arm=arm, runs=len(g))
        for tag, RR in (("old", {d: ref[("B2", d)] for d in covered}), ("new", new_ref)):
            Jr = g.delta.map(lambda d: RR[d]["J"])
            row[f"gap_{tag}"] = float((100 * (Jr - g.J) / Jr).mean())
            row[f"correct_{tag}"] = float(np.mean([(r.n_fbs_on == RR[r.delta]["n_fbs_on"]) and
                                                   (r.pattern == RR[r.delta]["pattern"]) for r in g.itertuples()]))
        pooled.append(row)
    pooled = pd.DataFrame(pooled)
    pooled.to_csv(os.path.join(OUT, "summary_e4_b2_rescored.csv"), index=False)

    n_beat = int(S[S["mode"] == "pos"].de_beats_ref.sum()) if "pos" in set(S["mode"]) else 0
    L = ["# DE reference check, world B, 2 FBS", "",
         "Generated by `de_reference_2fbs.py analyze`. Reference = the E4 B2 reference (best E4 run, "
         "floored by the 1-FBS optimum). diff = DE best J - reference J; positive means DE found a better "
         "configuration than any E4 run. Pattern = carrier bits, MBS1 * 2 + MBS2.", "",
         f"Deltas covered: {len(covered)} of {len(DELTAS)}. DE (pos) beats the reference at {n_beat} of them.", ""]
    cols = ["mode", "delta", "seeds", "de_best_J", "ref_J", "diff", "diff_pct", "seeds_at_or_above_ref",
            "de_n_fbs_on", "ref_n_fbs_on", "de_pattern", "ref_pattern", "same_decision", "ref_source"]
    fmt = {"delta": "{:.2f}", "de_best_J": "{:.4f}", "ref_J": "{:.4f}", "diff": "{:+.4f}", "diff_pct": "{:+.2f}"}
    L += ["## Best DE result per delta", ""] + _md(S.to_dict("records"), cols, fmt) + [""]
    L += ["## E4 B2 pooled over the covered deltas, old vs raised reference", "",
          "If DE never beats the reference, old and new are identical and the E4 B2 numbers stand.", ""]
    L += _md(pooled.to_dict("records"), ["arm", "runs", "gap_old", "gap_new", "correct_old", "correct_new"],
             {"gap_old": "{:.2f}", "gap_new": "{:.2f}", "correct_old": "{:.3f}", "correct_new": "{:.3f}"}) + [""]
    with open(os.path.join(OUT, "summary.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "analyze"])
    ap.add_argument("--modes", nargs="+", choices=["pos", "full"], default=["pos"])
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("--deltas", type=float, nargs="+", default=None, help="subset of the E4 deltas")
    ap.add_argument("--maxiter", type=int, default=200)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    cmd_run(a) if a.cmd == "run" else cmd_analyze(a)
