#!/usr/bin/env python3
"""E2: joint optimization vs. sequential (decoupled) decisions, on the exhaustive landscapes.

Policies, all scored with J = U~ (1 - P~)^delta (w = 0, beta = 1):
  joint                 best (FBS configuration, carrier pattern) pair.
  place-then-activate   best FBS configuration with every capacity carrier off, then
                        the best carrier pattern for that fixed FBS configuration.
  carrier-first         best carrier pattern for the macro-only network (FBS off), then
                        the best FBS configuration for that fixed pattern.
Also reports the stand-alone value of the capacity carrier (FBS off) and, at the
joint optimum's FBS position, what happens when the carrier is switched off.

Usage: python3 e2_sequential_baselines.py [--out ga_studies/e2_sequential_baselines]
"""
import argparse
import os

import numpy as np
import pandas as pd

from letterexp.building_loss import suffix
from letterexp.tables import Landscape, K_USERS

DELTAS = {"A": [0.0, 0.01, 0.02, 0.03, 0.04, 0.06, 0.10, 0.20],
          "B": [0.0, 0.02, 0.05, 0.08, 0.10, 0.15, 0.30, 0.60, 1.00]}


def policies(L, delta):
    J = L.J(delta)
    out = {}
    c, k = np.unravel_index(np.argmax(J), J.shape)
    out["joint"] = (c, k)
    c1 = int(np.argmax(J[:, 0]))                       # carriers off, FBS free
    out["place-then-activate"] = (c1, int(np.argmax(J[c1, :])))
    k1 = int(np.argmax(J[0, :]))                       # FBS off, carriers free
    out["carrier-first"] = (int(np.argmax(J[:, k1])), k1)
    return J, out


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(here, "ga_studies", "e2_sequential_baselines_typical_dbm_mw" + suffix()))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    rows, facts = [], []
    for world in ("A", "B"):
        L = Landscape(world, here)
        for d in DELTAS[world]:
            J, pol = policies(L, d)
            jstar = J[pol["joint"]]
            for name, (c, k) in pol.items():
                rows.append(dict(world=world, delta=d, policy=name, users=int(L.users[c, k]),
                                 controlled_power=float(L.power[c, k]), J=float(J[c, k]),
                                 J_gap_pct=100 * (jstar - J[c, k]) / jstar,
                                 fbs_on=int(L.fbs.on.iloc[c]), n_carriers=int(sum(L.patterns[k])),
                                 config=L.describe(c, k)))
        # structural facts at delta = 0
        J0, pol0 = policies(L, 0.0)
        cj, kj = pol0["joint"]
        none = L.users[0, 0]
        best_off = L.users[:, 0].max()
        facts.append(dict(world=world, label=L.label, P_n=L.p_n,
                          users_all_off=int(none),
                          carrier_alone_best=int(L.users[0, :].max()),
                          carrier_alone_gain=int(L.users[0, :].max() - none),
                          best_fbs_no_carrier=int(best_off),
                          joint_best=int(L.users[cj, kj]),
                          joint_config=L.describe(cj, kj),
                          joint_position_carrier_off=int(L.users[cj, 0]),
                          place_then_activate=int(L.users[pol0["place-then-activate"]]),
                          share_of_joint_gain_captured_pct=100 * (L.users[pol0["place-then-activate"]] - best_off)
                          / max(L.users[cj, kj] - best_off, 1)))
        if world == "B":
            # per-pattern stand-alone and with-FBS values
            for k, pat in enumerate(L.patterns):
                facts.append(dict(world="B", label=f"pattern {pat}",
                                  carrier_alone_best=int(L.users[0, k]),
                                  best_fbs_no_carrier=int(L.users[1:, k].max())))
    res = pd.DataFrame(rows)
    fx = pd.DataFrame(facts)
    res.to_csv(os.path.join(args.out, "policies_by_delta.csv"), index=False)
    fx.to_csv(os.path.join(args.out, "structural_facts.csv"), index=False)
    with open(os.path.join(args.out, "summary.md"), "w") as f:
        f.write("# E2: joint vs sequential decisions (exhaustive landscapes)\n\n")
        f.write("## Structural facts at delta = 0\n\n" + fx.to_markdown(index=False, floatfmt=".1f") + "\n\n")
        for w in ("A", "B"):
            t = res[res.world == w].pivot_table(index="delta", columns="policy", values=["users", "J_gap_pct"])
            f.write(f"## World {w}: users and J gap to joint (%)\n\n" + t.to_markdown(floatfmt=".2f") + "\n\n")
    print(open(os.path.join(args.out, "summary.md")).read())


if __name__ == "__main__":
    main()
