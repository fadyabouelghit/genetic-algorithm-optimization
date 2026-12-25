"""Exhaustive-landscape tables as dense arrays: FBS configuration x carrier pattern."""
import itertools
import os

import numpy as np
import pandas as pd

from letterexp.building_loss import suffix

K_USERS = 1000
P_M = 43.0          # dBm, per macro capacity carrier
P_FBS_MIN = 30.0    # dBm
P_FBS_MAX = 33.5    # dBm


def mw(dbm):
    """dBm to mW. An off station is 0 mW: mask it, because mw(0) is 1."""
    return 10.0 ** (np.asarray(dbm, dtype=float) / 10.0)


# Tables for the powers above. The old ones (FBS 7 to 10.5 dBm, macro 20 dBm, cost
# summed in dBm; the ending names the building loss, if it is on) stay in ga_exhaustive_results/ and ga_exhaustive_results_1fbs2mbs/.
TABLES = {
    "A": dict(path=f"ga_exhaustive_results_typical_dbm_mw{suffix()}/results.csv", caps=["mbs_capacity"],
              label="world A (1 MBS, 2 km x 1.5 km)"),
    "B": dict(path=f"ga_exhaustive_results_1fbs2mbs_typical_dbm_mw{suffix()}/results.csv",
              caps=["mbs1_capacity", "mbs2_capacity"],
              label="world B (2 MBS, 4 km x 3 km)"),
}


class Landscape:
    """users[c, k]: connected users for FBS configuration c and carrier pattern k.

    Row 0 of the FBS configurations is 'FBS off'. Columns follow self.patterns.
    """

    def __init__(self, world, root):
        spec = TABLES[world]
        self.world, self.caps, self.label = world, spec["caps"], spec["label"]
        cols = ["x", "y", "z", "power", "power_status", "connected", "fbs_connected"] + spec["caps"]
        df = pd.read_csv(os.path.join(root, spec["path"]), usecols=cols)
        p_on = df.loc[df["power_status"] == 1, "power"]
        assert p_on.min() >= P_FBS_MIN - 1e-6 and p_on.max() <= P_FBS_MAX + 1e-6, (
            f"{spec['path']} holds FBS powers {p_on.min():g} to {p_on.max():g} dBm, "
            f"expected {P_FBS_MIN:g} to {P_FBS_MAX:g}")
        for c in spec["caps"]:
            df[c] = df[c].astype(int)
        df["power_status"] = df["power_status"].astype(int)
        self.patterns = [tuple(p) for p in itertools.product([0, 1], repeat=len(spec["caps"]))]
        df["pat"] = 0
        for i, c in enumerate(spec["caps"]):
            df["pat"] += df[c] * (2 ** (len(spec["caps"]) - 1 - i))
        on = df[df.power_status == 1]
        keys = on[["x", "y", "z", "power"]].drop_duplicates().sort_values(["z", "x", "y", "power"])
        self.fbs = pd.concat([pd.DataFrame([dict(x=np.nan, y=np.nan, z=np.nan, power=0.0)]),
                              keys], ignore_index=True)
        self.fbs["on"] = np.r_[0, np.ones(len(keys), dtype=int)]
        idx = {k: i + 1 for i, k in enumerate(map(tuple, keys.to_numpy()))}
        n, m = len(self.fbs), len(self.patterns)
        self.users = np.full((n, m), -1, dtype=np.int32)
        self.fbs_users = np.zeros((n, m), dtype=np.int32)
        rows = on[["x", "y", "z", "power"]].to_numpy()
        ci = np.fromiter((idx[tuple(r)] for r in rows), dtype=np.int64, count=len(rows))
        self.users[ci, on["pat"].to_numpy()] = on["connected"].to_numpy()
        self.fbs_users[ci, on["pat"].to_numpy()] = on["fbs_connected"].to_numpy()
        off = df[df.power_status == 0]
        self.users[0, off["pat"].to_numpy()] = off["connected"].to_numpy()
        assert (self.users >= 0).all(), "landscape has missing cells"
        self.n_mbs = len(spec["caps"])
        self.p_n = float(mw(P_FBS_MAX) + self.n_mbs * mw(P_M))          # mW
        n_cap = np.array([sum(p) for p in self.patterns])
        fbs_mw = np.where(self.fbs["on"].to_numpy() == 1, mw(self.fbs["power"].to_numpy()), 0.0)
        self.power = fbs_mw[:, None] + mw(P_M) * n_cap[None, :]         # mW
        self.index = idx
        self.x_vals = np.sort(keys["x"].unique())
        self.y_vals = np.sort(keys["y"].unique())
        self.z_vals = np.sort(keys["z"].unique())
        self.p_vals = np.sort(keys["power"].unique())

    def J(self, delta, p_n=None):
        p_n = self.p_n if p_n is None else p_n
        u = self.users / K_USERS
        head = np.clip(1.0 - self.power / p_n, 0.0, None)
        return u * (head ** delta if delta > 0 else 1.0)

    def describe(self, c, k):
        r = self.fbs.iloc[c]
        fbs = "FBS off" if not r.on else f"FBS ({r.x:g},{r.y:g},{r.z:g}) {r.power:g} dBm"
        pat = self.patterns[k]
        car = "no carrier" if sum(pat) == 0 else (
            "carrier" if self.n_mbs == 1 else "carrier " + "+".join(str(i + 1) for i, b in enumerate(pat) if b))
        return f"{fbs}, {car}"
