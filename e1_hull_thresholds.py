#!/usr/bin/env python3
"""E1: closed-form activation thresholds vs. the exhaustive landscape and the GA sweep.

Background (letter contribution C2)
    With J = U~ (1 - P~)^delta, every configuration is a straight line in delta:
        ln J = ln U~ + delta * ln(1 - P~).
    The optimum over all configurations is the upper envelope of these lines, so
      * the optimal configuration changes only at isolated breakpoints,
      * only vertices of the upper convex hull of (ln(1-P~), ln U~) can be optimal,
      * the breakpoint between hull vertices A (more power) and B (less power) is
            delta* = ln(U_A/U_B) / ln[(P_n - P_B)/(P_n - P_A)],
        with P_n = N_F*P_max + N_M*P_m the cost normalizer. All powers are in mW.

What this script does (read-only on all inputs)
    1. Reads the exhaustive landscapes named in letterexp/tables.py (results.csv) and
       reduces them to the best user count per controllable-power level and state.
    2. Builds the Pareto set and the delta-reachable hull for each normalizer.
    3. Predicts the capacity-carrier and FBS switch-off thresholds two ways:
         exact     best "element on" vs best "element off" configuration;
         fallback  best "element on" vs the all-off network (what a search that
                   collapses to all-off would see). A search that is exact lands
                   on 'exact'; one that collapses to all-off lands on 'fallback'.
    4. Optional (--sweep): reads runs.csv files of a MATLAB GA sweep, estimates the
       observed knees (fraction of seeds with the element on crossing 0.5) with
       bootstrap CIs, and compares. The sweep must use the same powers, mW cost
       and building loss as the landscapes.
    5. Writes CSV tables, a markdown summary and IEEE single-column figures.

Notes
    * The exhaustive optimum is a grid optimum; see run_config.json beside results.csv.
    * GA_BUILDING_LOSS=on|off picks the landscape with or without the building loss.

Usage
    python3 e1_hull_thresholds.py [--out DIR] [--sweep "ga_studies/my_sweep_*/runs.csv"] [--boot 2000]
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import MultipleLocator, NullLocator, FuncFormatter  # noqa: E402

from letterexp.building_loss import loss_db, suffix  # noqa: E402
from letterexp.tables import K_USERS, P_FBS_MAX, P_M, TABLES, mw  # noqa: E402

MW_FBS_MAX = float(mw(P_FBS_MAX))    # mW, FBS power upper bound
MW_CARRIER = float(mw(P_M))          # mW, per macro capacity carrier
MIN_HEADROOM = 1e-9                  # below this 1 - P/P_n is 0 up to rounding

LANDSCAPES = {"1fbs1mbs": TABLES["A"], "1fbs2mbs": TABLES["B"]}

# scenario -> (landscape, normalizer P_n, GA code or None, note)
SCENARIOS = [
    ("1 FBS, 1 MBS", "1fbs1mbs", MW_FBS_MAX + 1 * MW_CARRIER, "1-1-1", ""),
    ("1 FBS, 2 MBS", "1fbs2mbs", MW_FBS_MAX + 2 * MW_CARRIER, "1-2-1", ""),
]

# IEEE palette slots (validated: CVD dE 26.6, normal dE 35.2; orange < 3:1 so
# every series also carries a marker shape, a line style and a direct label).
C_BLUE, C_ORANGE, C_GREY = "#257de0", "#f47230", "#8c8c8c"


# ----------------------------------------------------------------------------- landscape
def load_compact(spec, root):
    """Best user count per (controlled power, FBS state, carrier pattern)."""
    cols = ["power_status", "connected", "controlled_power"] + spec["caps"]
    df = pd.read_csv(os.path.join(root, spec["path"]), usecols=cols)
    df["fbs_on"] = df["power_status"].fillna(0).astype(int)
    for c in spec["caps"]:
        df[c] = df[c].fillna(0).astype(int)
    g = df.groupby(["controlled_power", "fbs_on"] + spec["caps"], as_index=False)["connected"].max()
    g["n_cap"] = g[spec["caps"]].sum(axis=1)
    g["fbs_power"] = np.where(g["fbs_on"] == 1, g["controlled_power"] - MW_CARRIER * g["n_cap"], np.nan)   # mW
    g["state"] = g.apply(lambda r: state_label(r, spec["caps"]), axis=1)
    return g


def state_label(r, caps):
    parts = []
    if r["fbs_on"]:
        parts.append(f"FBS {round(10 * np.log10(r['fbs_power']), 2):g} dBm")
    on = [i + 1 for i, c in enumerate(caps) if r[c]]
    if on:
        parts.append("carrier" if len(caps) == 1 else "carrier " + "+".join(map(str, on)))
    return " + ".join(parts) if parts else "all off"


def frontier(compact):
    """Best configuration per controllable-power level."""
    idx = compact.groupby("controlled_power")["connected"].idxmax()
    return compact.loc[idx].sort_values("controlled_power").reset_index(drop=True)


def pareto(front):
    keep, best = [], -1
    for _, r in front.iterrows():          # ascending power
        if r["connected"] > best:
            keep.append(r)
            best = r["connected"]
    return pd.DataFrame(keep).reset_index(drop=True)


def coords(df, pn):
    head = 1.0 - df["controlled_power"].to_numpy() / pn
    s = np.log(np.where(head > MIN_HEADROOM, head, 1e-300))
    u = np.log(df["connected"].to_numpy() / K_USERS)
    return s, u


def below_full(df, pn):
    """Rows with power headroom left; at full power J is 0 for every delta > 0."""
    return df[1.0 - df["controlled_power"] / pn > MIN_HEADROOM]


def hull(par, pn):
    """Upper hull vertices reachable for some delta > 0, ascending power."""
    pts = below_full(par, pn).sort_values("controlled_power").reset_index(drop=True)
    s, u = coords(pts, pn)
    H = []
    for i in range(len(pts)):
        while len(H) >= 2:
            a, b = H[-2], H[-1]
            t_ab = (u[b] - u[a]) / (s[a] - s[b])
            t_bi = (u[i] - u[b]) / (s[b] - s[i])
            if t_bi >= t_ab:
                H.pop()
            else:
                break
        H.append(i)
    hv = pts.loc[H].reset_index(drop=True)
    hs, hu = coords(hv, pn)
    hv["delta_switch_to_prev"] = np.r_[np.nan, (hu[1:] - hu[:-1]) / (hs[:-1] - hs[1:])]
    hv["optimal_delta_lo"] = np.r_[hv["delta_switch_to_prev"].to_numpy()[1:], 0.0]
    hv["optimal_delta_hi"] = np.r_[np.inf, hv["delta_switch_to_prev"].to_numpy()[1:]]
    return hv


def best_logJ(points, pn, deltas):
    s, u = coords(points, pn)
    ok = np.isfinite(s) & (s > -600)
    return (u[ok, None] + s[ok, None] * deltas[None, :]).max(axis=0)


def crossing(on_pts, off_pts, pn, hi=20.0):
    """Smallest delta > 0 at which the best 'off' configuration overtakes the best 'on' one."""
    grid = np.linspace(1e-6, hi, 200001)
    f = best_logJ(on_pts, pn, grid) - best_logJ(off_pts, pn, grid)
    if f[0] <= 0:
        return 0.0
    idx = np.flatnonzero(f <= 0)
    if idx.size == 0:
        return np.inf
    lo, hi_ = grid[idx[0] - 1], grid[idx[0]]
    for _ in range(60):
        mid = 0.5 * (lo + hi_)
        fm = best_logJ(on_pts, pn, np.array([mid]))[0] - best_logJ(off_pts, pn, np.array([mid]))[0]
        lo, hi_ = (mid, hi_) if fm > 0 else (lo, mid)
    return 0.5 * (lo + hi_)


def predicted_thresholds(compact, pn):
    alloff = compact[(compact.fbs_on == 0) & (compact.n_cap == 0)]
    out = {}
    out["carrier_exact"] = crossing(compact[compact.n_cap >= 1], compact[compact.n_cap == 0], pn)
    out["carrier_fallback"] = crossing(compact[compact.n_cap >= 1], alloff, pn)
    out["fbs_exact"] = crossing(compact[compact.fbs_on == 1], compact[compact.fbs_on == 0], pn)
    out["fbs_fallback"] = crossing(compact[compact.fbs_on == 1], alloff, pn)
    return out


# ----------------------------------------------------------------------------- GA sweep
def load_ga(root, pattern):
    files = sorted(glob.glob(os.path.join(root, pattern)))
    if not files:
        raise SystemExit(f"--sweep: no file matches {pattern}")
    frames = []
    for f in files:
        d = pd.read_csv(f)
        d["study_dir"] = os.path.basename(os.path.dirname(f))
        frames.append(d)
    ga = pd.concat(frames, ignore_index=True)
    if "error" in ga:
        ga = ga[ga["error"].isna()]
    n0 = len(ga)
    ga = ga.sort_values("study_dir").drop_duplicates(
        ["code", "gaControlsMbsCapacity", "gamma", "gaSeed"], keep="last")
    ga["carrier_on"] = (ga["num_active_capacity_carriers"] > 0).astype(float)
    ga["fbs_any_on"] = (ga["num_active_fbs"] > 0).astype(float)
    return ga, n0 - len(ga), files


def first_crossing(x, y, level=0.5):
    for i in range(1, len(x)):
        if y[i - 1] > level >= y[i]:
            return x[i - 1] + (y[i - 1] - level) / (y[i - 1] - y[i]) * (x[i] - x[i - 1])
    return np.nan


def knee(ga_code, col, boot, rng, min_n=10):
    by = {g: d[col].to_numpy() for g, d in ga_code.groupby("gamma") if len(d) >= min_n}
    gs = np.array(sorted(by))
    means = np.array([by[g].mean() for g in gs])
    k = first_crossing(gs, means)
    ks = []
    for _ in range(boot):
        m = np.array([rng.choice(by[g], size=len(by[g])).mean() for g in gs])
        ks.append(first_crossing(gs, m))
    ks = np.array(ks)
    ks = ks[np.isfinite(ks)]
    lo, hi = (np.percentile(ks, [2.5, 97.5]) if ks.size else (np.nan, np.nan))
    return k, lo, hi


def curve(ga_code, col, boot, rng, min_n=10):
    rows = []
    for g, d in ga_code.groupby("gamma"):
        v = d[col].to_numpy()
        if len(v) < min_n:
            continue
        bs = np.array([rng.choice(v, size=len(v)).mean() for _ in range(boot)])
        rows.append(dict(gamma=g, n=len(v), mean=v.mean(),
                         ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5),
                         mean_users=d["total_connected_users"].mean(),
                         mean_controlled_power=d["controlled_power"].mean(),
                         mean_active_fbs=d["num_active_fbs"].mean(),
                         mean_bestFit=d["bestFit"].mean()))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- figures
def ieee_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "Nimbus Roman", "Nimbus Roman No9 L", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7,
        "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "ps.fonttype": 42,           # no Type 3 fonts (EDAS)
        "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    })


def fig_hull(hulls, out):
    """hulls: list of (pareto_df, pn, hull_df, colour, marker, linestyle, label). Users are relative to all off."""
    fig, ax = plt.subplots(figsize=(3.5, 2.35))
    for par, pn, hv, c, mk, ls, lab in hulls:
        pts = below_full(par, pn)
        u0 = pts["connected"].iloc[0]                  # lowest power = all off
        x, y = 1 - pts["controlled_power"] / pn, pts["connected"] / u0
        on_hull = pts["controlled_power"].isin(hv["controlled_power"])
        ax.plot(1 - hv["controlled_power"] / pn, hv["connected"] / u0, ls=ls, color=c, lw=1.0, zorder=2)
        ax.scatter(x[on_hull], y[on_hull], s=16, marker=mk, color=c,
                   edgecolor="white", linewidth=0.6, zorder=3, label=lab)
        ax.scatter(x[~on_hull], y[~on_hull], s=14, marker=mk, facecolor="white",
                   edgecolor=c, linewidth=0.8, zorder=3)
        # annotate the carrier and FBS switch edges with their slopes
        for i in range(1, len(hv)):
            a, b = hv.iloc[i], hv.iloc[i - 1]          # a: more power, b: less power
            if a["n_cap"] != b["n_cap"] or a["fbs_on"] != b["fbs_on"]:
                xm = np.sqrt((1 - a["controlled_power"] / pn) * (1 - b["controlled_power"] / pn))
                ym = np.sqrt(a["connected"] * b["connected"]) / u0
                ax.annotate(rf"$\delta^*={a['delta_switch_to_prev']:.3f}$", (xm, ym), xytext=(4, 3),
                            textcoords="offset points", ha="left", fontsize=6.5, color=c)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(MultipleLocator(0.05))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.2f}"))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xlabel(r"Power headroom $1-\tilde{P}$ (log scale)")
    ax.set_ylabel("Users relative to all off (log scale)")
    ax.grid(True, which="major", color="0.9", lw=0.5, zorder=0)
    ax.set_xlim(right=3.0)
    leg = ax.legend(loc="lower left", frameon=False, handletextpad=0.3, borderaxespad=0.2)
    leg.set_title("filled: hull vertex, hollow: Pareto, never optimal", prop={"size": 6})
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"fig_e1_hull.{ext}"), dpi=300)
    plt.close(fig)


def fig_knee(curves, brackets, out):
    """curves: list of (df, colour, marker, linestyle, label); brackets: list of (lo, hi, colour)."""
    fig, ax = plt.subplots(figsize=(3.5, 2.1))
    for lo, hi, c in brackets:
        ax.axvspan(lo, hi, color=c, alpha=0.15, lw=0, zorder=0)
        ax.axvline(lo, color=c, lw=0.8, ls=":", zorder=1)
    for df, c, mk, ls, lab in curves:
        yerr = np.vstack([df["mean"] - df["ci_lo"], df["ci_hi"] - df["mean"]])
        ax.errorbar(df["gamma"], df["mean"], yerr=yerr, color=c, marker=mk, ms=4, lw=1.0, ls=ls,
                    elinewidth=0.6, capsize=1.5, mec="white", mew=0.5, label=lab, zorder=3)
    ax.set_xlabel(r"Power penalty $\delta$")
    ax.set_ylabel("Seeds with carrier on")
    ax.set_ylim(-0.05, 1.08)
    ax.grid(True, axis="y", color="0.9", lw=0.5, zorder=0)
    handles, labels = ax.get_legend_handles_labels()
    from matplotlib.patches import Patch
    handles.append(Patch(color="0.6", alpha=0.3, lw=0))
    labels.append(r"predicted $\delta^*$ range")
    ax.legend(handles, labels, loc="center right", bbox_to_anchor=(1.0, 0.6), frameon=False,
              handletextpad=0.4)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"fig_e1_knee.{ext}"), dpi=300)
    plt.close(fig)


# ----------------------------------------------------------------------------- main
def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", default=here)
    ap.add_argument("--out", default=os.path.join(here, "ga_studies", "e1_hull_thresholds_typical_dbm_mw" + suffix()))
    ap.add_argument("--sweep", help="glob for runs.csv files of a MATLAB GA sweep, relative to --root")
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261203)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    ieee_style()

    compacts = {k: load_compact(v, args.root) for k, v in LANDSCAPES.items()}
    ga, n_dupes, ga_files = load_ga(args.root, args.sweep) if args.sweep else (None, 0, [])

    pareto_rows, hull_rows, thr_rows, curve_rows = [], [], [], []
    hull_cache = {}
    for name, land, pn, code, note in SCENARIOS:
        comp = compacts[land]
        par = pareto(frontier(comp))
        hv = hull(par, pn)
        hull_cache[name] = (par, hv, pn)
        p = par.copy()
        p["scenario"], p["P_n"] = name, pn
        p["on_hull"] = p["controlled_power"].isin(hv["controlled_power"])
        p["headroom"] = 1 - p["controlled_power"] / pn
        pareto_rows.append(p)
        h = hv.copy()
        h["scenario"], h["P_n"] = name, pn
        hull_rows.append(h)

        pred = predicted_thresholds(comp, pn)
        for elem, col in (("capacity carrier", "carrier_on"), ("FBS", "fbs_any_on")):
            key = "carrier" if elem == "capacity carrier" else "fbs"
            row = dict(scenario=name, element=elem, P_n=pn,
                       delta_exact=pred[f"{key}_exact"], delta_fallback=pred[f"{key}_fallback"],
                       ga_code="", ga_knee=np.nan, ga_knee_ci_lo=np.nan, ga_knee_ci_hi=np.nan,
                       note=note)
            if ga is not None and (ga.code == code).any():
                sub = ga[(ga.code == code) & (ga.gaControlsMbsCapacity == 1)]
                k, lo, hi = knee(sub, col, args.boot, rng)
                row.update(ga_code=code, ga_knee=k, ga_knee_ci_lo=lo, ga_knee_ci_hi=hi)
                c = curve(sub, col, args.boot, rng)
                c["scenario"], c["element"], c["ga_code"] = name, elem, code
                curve_rows.append(c)
            lo_b, hi_b = sorted([row["delta_exact"], row["delta_fallback"]])
            row["ga_within_bracket"] = (bool(lo_b - 1e-9 <= row["ga_knee"] <= hi_b + 1e-9)
                                        if np.isfinite(row["ga_knee"]) else "")
            thr_rows.append(row)

    pareto_df = pd.concat(pareto_rows, ignore_index=True)
    hull_df = pd.concat(hull_rows, ignore_index=True)
    thr_df = pd.DataFrame(thr_rows)

    keep = ["scenario", "P_n", "controlled_power", "headroom", "connected", "state", "fbs_on", "n_cap", "on_hull"]
    pareto_df[keep].to_csv(os.path.join(args.out, "pareto_points.csv"), index=False)
    hull_df[["scenario", "P_n", "controlled_power", "connected", "state", "delta_switch_to_prev",
             "optimal_delta_lo", "optimal_delta_hi"]].to_csv(os.path.join(args.out, "hull_vertices.csv"), index=False)
    thr_df.to_csv(os.path.join(args.out, "thresholds_predicted_vs_observed.csv"), index=False)

    # figures
    styles = [(C_BLUE, "o", "-"), (C_ORANGE, "s", "--")]
    fig_hull([(*[hull_cache[n][i] for i in (0, 2, 1)], *st, n) for (n, *_), st in zip(SCENARIOS, styles)], args.out)
    if curve_rows:
        curve_df = pd.concat(curve_rows, ignore_index=True)
        curve_df.to_csv(os.path.join(args.out, "ga_activation_curves.csv"), index=False)
        cc = curve_df[curve_df.element == "capacity carrier"]
        t = thr_df[thr_df.element == "capacity carrier"].set_index("scenario")
        got = [(n, st) for (n, *_), st in zip(SCENARIOS, styles) if (cc.scenario == n).any()]
        fig_knee([(cc[cc.scenario == n], *st, "GA, " + n) for n, st in got],
                 [(*sorted([t.loc[n, "delta_exact"], t.loc[n, "delta_fallback"]]), st[0]) for n, st in got], args.out)

    write_summary(args, thr_df, hull_df, pareto_df, ga_files, n_dupes)
    print(open(os.path.join(args.out, "summary.md")).read())


def fmt(v, nd=3):
    if isinstance(v, str):
        return v
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "n/a"
    return f"{v:.{nd}f}"


def write_summary(args, thr, hull_df, pareto_df, ga_files, n_dupes):
    L = ["# E1: activation thresholds, hull prediction vs GA sweep", "",
         "Generated by `e1_hull_thresholds.py`. All inputs are read-only.", "",
         "## Predicted vs observed switch-off thresholds", "",
         "| Scenario | Element | P_n (mW) | delta* exact | delta* fallback | GA knee [95% CI] | GA in bracket |",
         "|---|---|---|---|---|---|---|"]
    for _, r in thr.iterrows():
        ga = (f"{fmt(r.ga_knee)} [{fmt(r.ga_knee_ci_lo)}, {fmt(r.ga_knee_ci_hi)}]"
              if r.ga_code else "not run")
        L.append(f"| {r.scenario} | {r.element} | {r.P_n:.1f} | {fmt(r.delta_exact)} | "
                 f"{fmt(r.delta_fallback)} | {ga} | {r.ga_within_bracket} |")
    L += ["", "exact: best configuration with the element on vs best with it off. "
          "fallback: best with it on vs the all-off network. GA knee: delta where the "
          "fraction of the seeds with the element on crosses 0.5 (linear interpolation, "
          f"{args.boot} bootstrap resamples of seeds).", ""]
    for scen in hull_df.scenario.unique():
        h = hull_df[hull_df.scenario == scen]
        p = pareto_df[pareto_df.scenario == scen]
        L += [f"## Hull: {scen} (P_n = {h.P_n.iloc[0]:g} mW)", "",
              f"Pareto points: {len(p)}; reachable by some delta > 0: {int(p.on_hull.sum())}.", "",
              "| Configuration | Power (mW) | Users | Optimal for delta in |", "|---|---|---|---|"]
        for _, r in h.iterrows():
            hi = "inf" if not np.isfinite(r.optimal_delta_hi) else f"{r.optimal_delta_hi:.4f}"
            L.append(f"| {r.state} | {r.controlled_power:.1f} | {int(r.connected)} | "
                     f"({r.optimal_delta_lo:.4f}, {hi}] |")
        never = p[~p.on_hull]
        if len(never):
            L += ["", "Pareto-optimal but never optimal for delta > 0: " +
                  "; ".join(f"{s} ({c:.1f} mW, {int(u)} users)" for s, c, u in
                            zip(never.state, never.controlled_power, never.connected))]
        L.append("")
    L += ["## Inputs", "", "- " + "\n- ".join(v["path"] for v in LANDSCAPES.values()),
          *[f"- {os.path.relpath(f, args.root)}" for f in ga_files],
          *([f"- duplicate GA rows dropped (same code, arm, delta, seed): {n_dupes}"] if ga_files else []), "",
          "## Caveats", "",
          f"- Building loss: {loss_db():g} dB.",
          "- Power is in mW: active FBS power plus one macro power per active capacity carrier.",
          "- The exhaustive optimum is a grid optimum; see run_config.json beside each results.csv."]
    with open(os.path.join(args.out, "summary.md"), "w") as f:
        f.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
