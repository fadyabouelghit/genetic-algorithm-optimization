#!/usr/bin/env python3
"""E3 / E4: GA variants against ground truth, equal channel-map budget.

E3  world A (paper world: 1 MBS, 2 km x 1.5 km), 1 FBS. Ground truth: exhaustive table.
E4  world B (2 MBS, 4 km x 3 km): 1 FBS (ground truth: exhaustive table) and
    2 FBS (no enumeration possible; reference = best configuration found by any
    run, never below the 1-FBS optimum rescored at the 2-FBS normalizer).

Arms (population 15 unless noted; budget counted in channel maps = FBS positions evaluated):
  std       MATLAB GA port, 20 generations                  (300 x N_F maps)
  std10     MATLAB GA port, 200 generations                 (3000 x N_F maps)
  pos       position-only GA, exact inner on/off/power/carrier, 20 generations (300 x N_F maps)
  pos+      pos with plateau-aware selection (ties ordered by best all-FBS-on cost)

Usage:
  python3 e3_e4_ga_comparison.py run --exp e3 [--seeds 30 --workers 4]
  python3 e3_e4_ga_comparison.py analyze --exp e3
Runs are appended to <out>/runs.jsonl; re-running skips finished runs.
"""
import argparse
import json
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from letterexp import ga  # noqa: E402
from letterexp.building_loss import suffix  # noqa: E402
from letterexp.problems import ProblemA, ProblemB, cost  # noqa: E402
from letterexp.tables import Landscape, P_FBS_MAX, P_M, mw  # noqa: E402

ARMS = {"std": dict(variant="std"), "std10": dict(variant="std", gens=200),
        "pos": dict(variant="pos"), "pos+": dict(variant="pos", tiebreak=True)}
ARM_LABEL = {"std": "Standard GA", "std10": r"Standard GA, 10$\times$ budget",
             "pos": "Position-only GA", "pos+": "Position-only GA + tie-break"}
DELTAS = {"e3": [0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25],
          "e4": [0.0, 0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.20, 0.30, 0.50, 0.80, 1.00, 1.20]}
SCEN = {"e3": [("A1", "world A, 1 FBS, 1 MBS")],
        "e4": [("B1", "world B, 1 FBS, 2 MBS"), ("B2", "world B, 2 FBS, 2 MBS")]}
OUT = {"e3": "e3_ga_vs_exhaustive_typical_dbm_mw" + suffix(), "e4": "e4_scale_world_b_typical_dbm_mw" + suffix()}

_P = {}


def _init(exp):
    if exp == "e3":
        _P["A1"] = ProblemA(HERE)
    else:
        from letterexp.worldb import WorldB
        wb = WorldB(HERE)
        wb.set_power_law("dbm")
        LB = Landscape("B", HERE)
        _P["B1"] = ProblemB(wb, 1, LB)
        _P["B2"] = ProblemB(wb, 2, LB)


def _task(t):
    scen, arm, delta, seed = t
    r = ga.run(_P[scen], delta, seed, **ARMS[arm])
    r.pop("genome", None)
    r.pop("J_on", None)
    return dict(scenario=scen, arm=arm, delta=delta, seed=seed,
                **{k: (float(v) if isinstance(v, (np.floating, float)) else int(v)) for k, v in r.items()})


def cmd_run(args):
    out = os.path.join(HERE, "ga_studies", OUT[args.exp])
    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, "runs.jsonl")
    done = set()
    if os.path.exists(path):
        for line in open(path):
            d = json.loads(line)
            done.add((d["scenario"], d["arm"], d["delta"], d["seed"]))
    tasks = [(s, a, d, k) for s, _ in SCEN[args.exp] for a in ARMS for d in DELTAS[args.exp]
             for k in range(args.seeds) if (s, a, d, k) not in done]
    tasks.sort(key=lambda t: (t[1].startswith("pos") and t[0] == "B2"), reverse=True)  # slow ones first
    print(f"{len(done)} done, {len(tasks)} to run", flush=True)
    # Each worker loads the problems itself: macOS starts workers without the parent's data.
    with Pool(args.workers, initializer=_init, initargs=(args.exp,)) as pool, open(path, "a") as f:
        for i, row in enumerate(pool.imap_unordered(_task, tasks, chunksize=4)):
            f.write(json.dumps(row) + "\n")
            f.flush()
            if i % 20 == 0:
                print(f"{i + 1}/{len(tasks)}", flush=True)
    print("finished", flush=True)


# ----------------------------------------------------------------------------- analysis
def wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def references(exp, runs):
    """Reference J and decision per (scenario, delta)."""
    ref = {}
    if exp == "e3":
        pa = ProblemA(HERE)
        for d in DELTAS[exp]:
            ref[("A1", d)] = dict(pa.optimum(d), source="exhaustive")
        return ref
    LB = Landscape("B", HERE)
    for d in DELTAS[exp]:
        J = LB.J(d)
        c, k = np.unravel_index(np.argmax(J), J.shape)
        ref[("B1", d)] = dict(J=float(J[c, k]), users=int(LB.users[c, k]), power=float(LB.power[c, k]),
                              n_fbs_on=int(c > 0), pattern=int(k), source="exhaustive")
        # 2 FBS: best found by any run, floored by the 1-FBS optimum at the 2-FBS normalizer
        J2 = LB.J(d, p_n=float(2 * mw(P_FBS_MAX) + 2 * mw(P_M)))
        c2, k2 = np.unravel_index(np.argmax(J2), J2.shape)
        lb = dict(J=float(J2[c2, k2]), users=int(LB.users[c2, k2]), power=float(LB.power[c2, k2]),
                  n_fbs_on=int(c2 > 0), pattern=int(k2), source="1-FBS optimum (lower bound)")
        sub = runs[(runs.scenario == "B2") & (runs.delta == d)]
        if len(sub):
            b = sub.loc[sub.J.idxmax()]
            if b.J > lb["J"]:
                lb = dict(J=float(b.J), users=int(b.users), power=float(b.power), n_fbs_on=int(b.n_fbs_on),
                          pattern=int(b.pattern), source=f"best run ({b.arm}, seed {int(b.seed)})")
        ref[("B2", d)] = lb
    return ref


def cmd_analyze(args, boot=2000):
    out = os.path.join(HERE, "ga_studies", OUT[args.exp])
    runs = pd.read_json(os.path.join(out, "runs.jsonl"), lines=True)
    runs["delta"] = runs["delta"].round(6)
    runs = runs.drop_duplicates(["scenario", "arm", "delta", "seed"], keep="last")
    ref = references(args.exp, runs)
    runs["J_ref"] = [ref[(s, d)]["J"] for s, d in zip(runs.scenario, runs.delta)]
    runs["gap_pct"] = 100 * (runs.J_ref - runs.J) / runs.J_ref
    runs["correct"] = [(r.n_fbs_on == ref[(r.scenario, r.delta)]["n_fbs_on"]) and
                       (r.pattern == ref[(r.scenario, r.delta)]["pattern"]) for r in runs.itertuples()]
    runs["carrier_on"] = (runs.pattern > 0).astype(int)
    runs.to_csv(os.path.join(out, "runs.csv"), index=False)
    rng = np.random.default_rng(7)
    rows = []
    for (s, a, d), g in runs.groupby(["scenario", "arm", "delta"]):
        v = g.gap_pct.to_numpy()
        bs = [rng.choice(v, len(v)).mean() for _ in range(boot)]
        lo, hi = wilson(int(g.correct.sum()), len(g))
        R = ref[(s, d)]
        rows.append(dict(scenario=s, arm=a, delta=d, n=len(g), gap_mean=v.mean(),
                         gap_ci_lo=np.percentile(bs, 2.5), gap_ci_hi=np.percentile(bs, 97.5),
                         gap_max=v.max(), correct=g.correct.mean(), correct_lo=lo, correct_hi=hi,
                         users_mean=g.users.mean(), carrier_on=g.carrier_on.mean(),
                         fbs_on_mean=g.n_fbs_on.mean(), ref_J=R["J"], ref_users=R["users"],
                         ref_n_fbs_on=R["n_fbs_on"], ref_pattern=R["pattern"], ref_source=R["source"]))
    S = pd.DataFrame(rows)
    S.to_csv(os.path.join(out, "summary_by_delta.csv"), index=False)
    pooled = runs.groupby(["scenario", "arm"]).agg(
        runs=("gap_pct", "size"), gap_mean=("gap_pct", "mean"), gap_p95=("gap_pct", lambda x: np.percentile(x, 95)),
        gap_max=("gap_pct", "max"), correct=("correct", "mean"), map_evals=("map_evals", "first")).reset_index()
    pooled.to_csv(os.path.join(out, "summary_pooled.csv"), index=False)
    figures(args.exp, S, out)
    write_md(args.exp, S, pooled, runs, out)
    print(open(os.path.join(out, "summary.md")).read())


def _thresholds(scen):
    """Exact switch-off thresholds from E1 (dotted lines), when a ground-truth landscape exists."""
    f = os.path.join(HERE, "ga_studies", "e1_hull_thresholds_typical_dbm_mw" + suffix(), "thresholds_predicted_vs_observed.csv")
    name = {"A1": "1 FBS, 1 MBS", "B1": "1 FBS, 2 MBS"}.get(scen)
    if name is None or not os.path.exists(f):
        return []
    t = pd.read_csv(f)
    t = t[t.scenario == name]
    lab = {"capacity carrier": r"$\delta^*$ carrier", "FBS": r"$\delta^*$ FBS"}
    return [(lab[r.element], r.delta_exact) for r in t.itertuples() if np.isfinite(r.delta_exact)]


def figures(exp, S, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["Times New Roman", "Times", "Nimbus Roman", "DejaVu Serif"],
        "mathtext.fontset": "stix", "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 6.5,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": 0.6,
        "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.02})
    style = {"std": ("#257de0", "o", "-"), "std10": ("#f47230", "s", "--"),
             "pos": ("#00b894", "^", "-."), "pos+": ("#f2a600", "D", ":")}
    for scen, label in SCEN[exp]:
        sub = S[S.scenario == scen]
        has_truth = scen != "B2"
        fig, axes = plt.subplots(2, 1, figsize=(3.5, 3.6), sharex=True)
        for a in ARMS:
            g = sub[sub.arm == a].sort_values("delta")
            c, m, ls = style[a]
            axes[0].errorbar(g.delta, g.gap_mean, yerr=[g.gap_mean - g.gap_ci_lo, g.gap_ci_hi - g.gap_mean],
                             color=c, marker=m, ls=ls, ms=3.5, lw=1.0, elinewidth=0.6, capsize=1.5,
                             mec="white", mew=0.4, label=ARM_LABEL[a])
            axes[1].errorbar(g.delta, g.correct, yerr=[g.correct - g.correct_lo, g.correct_hi - g.correct],
                             color=c, marker=m, ls=ls, ms=3.5, lw=1.0, elinewidth=0.6, capsize=1.5,
                             mec="white", mew=0.4)
        thr = _thresholds(scen)
        for name, d in thr:
            for ax in axes:
                ax.axvline(d, color="0.55", lw=0.7, ls=(0, (1, 2)), zorder=0)
            axes[1].annotate(name, (d, 0.02), xytext=(2, 0), textcoords="offset points",
                             fontsize=6, color="0.35", rotation=90, va="bottom")
        axes[0].set_ylabel("Gap to " + ("optimum" if has_truth else "best known") + " (%)")
        axes[1].set_ylabel("Correct on/off decisions")
        axes[1].set_xlabel(r"Power penalty $\delta$")
        axes[1].set_ylim(-0.05, 1.05)
        for ax in axes:
            ax.grid(True, axis="y", color="0.9", lw=0.5)
        axes[0].set_ylim(bottom=0)
        axes[0].legend(loc="upper right", frameon=False, ncol=1)
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(out, f"fig_{exp}_{scen}.{ext}"), dpi=300)
        plt.close(fig)


def write_md(exp, S, pooled, runs, out):
    L = [f"# {exp.upper()}: GA variants vs " + ("exhaustive optimum" if exp == "e3" else "ground truth / best known"),
         "", "Generated by `e3_e4_ga_comparison.py`. Gap = 100 (J_ref - J) / J_ref. Correct = number of active "
         "FBSs and carrier pattern equal to the reference configuration's.", "",
         "## Pooled over all delta values", "", pooled.to_markdown(index=False, floatfmt=".3f"), ""]
    for scen, label in SCEN[exp]:
        sub = S[S.scenario == scen]
        L += [f"## {label}: mean gap (%) by delta", "",
              sub.pivot(index="delta", columns="arm", values="gap_mean")[list(ARMS)].to_markdown(floatfmt=".2f"), "",
              f"## {label}: correct on/off decisions by delta", "",
              sub.pivot(index="delta", columns="arm", values="correct")[list(ARMS)].to_markdown(floatfmt=".2f"), "",
              f"## {label}: reference per delta", "",
              sub[sub.arm == "std"][["delta", "ref_J", "ref_users", "ref_n_fbs_on", "ref_pattern", "ref_source"]]
              .to_markdown(index=False, floatfmt=".4f"), ""]
    with open(os.path.join(out, "summary.md"), "w") as f:
        f.write("\n".join(L) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "analyze"])
    ap.add_argument("--exp", choices=["e3", "e4"], required=True)
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    cmd_run(a) if a.cmd == "run" else cmd_analyze(a)
