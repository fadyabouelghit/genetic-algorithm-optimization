"""Check the world-B evaluator against the MATLAB exhaustive table (exact match required)."""
import os
import sys

import numpy as np
import pandas as pd

from letterexp.tables import TABLES
from letterexp.worldb import WorldB


def main(root, n=4000, seed=1):
    df = pd.read_csv(os.path.join(root, TABLES["B"]["path"]),
                     usecols=["x", "y", "z", "power", "power_status", "mbs1_capacity", "mbs2_capacity",
                              "connected", "fbs_connected", "mbs_cov_connected", "mbs_cap_connected"])
    rng = np.random.default_rng(seed)
    on = df[df.power_status == 1].sample(n, random_state=seed)
    off = df[df.power_status == 0]
    wb = WorldB(root)
    report = {}
    for law in ("dbm", "linear"):
        wb.set_power_law(law)
        g = wb.cell(on.x.to_numpy(), on.y.to_numpy())
        zi = wb.zidx(on.z.to_numpy())
        S = (wb.fbs[zi, g, :].astype(np.float64) * wb.scale(on.power.to_numpy())[:, None])[:, None, :]
        caps = on[["mbs1_capacity", "mbs2_capacity"]].to_numpy()
        r = wb.evaluate(S, caps)
        S0 = np.zeros((len(off), 1, 1000))
        r0 = wb.evaluate(S0, off[["mbs1_capacity", "mbs2_capacity"]].to_numpy())
        ok = {k: int((r[k] == on[c].to_numpy()).sum()) for k, c in
              [("users", "connected"), ("fbs_users", "fbs_connected"),
               ("cov_users", "mbs_cov_connected"), ("cap_users", "mbs_cap_connected")]}
        ok["fbs_off_rows"] = int((r0["users"] == off.connected.to_numpy()).sum())
        report[law] = ok
        print(law, ok, "of", n, "and", len(off), "fbs-off rows")
    best = max(report, key=lambda k: report[k]["users"])
    exact = report[best]["users"] == n and report[best]["fbs_off_rows"] == len(off)
    print("power law:", best, "| exact match:", exact)
    return best, exact, report


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.getcwd())
