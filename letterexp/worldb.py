"""Fast evaluator for world B (2 MBS, 4 km x 3 km), any number of FBSs, from cached maps.

Mirrors ga_exhaustive_1fbs2mbs.m (eval_fast2, sample_nearest, seed-0 users) with
the FBS term generalized to N FBSs. Slot order for ties: [FBS 1..N, MBS1 cov,
MBS1 cap, MBS2 cov, MBS2 cap], strict '>' keeps the earlier slot.
Validated against the exhaustive table (letterexp.tables) by validate_worldb.py.
"""
import glob
import os

import h5py
import numpy as np

from letterexp.building_loss import loss_db
from letterexp.tables import P_FBS_MAX, P_FBS_MIN, P_M

W, H, K_USERS = 4000, 3000, 1000
NOISE, THR_DB = 1e-11, 5.0
P_REF = 10.5          # dBm at which the saved FBS maps (ref10.50) were computed
Z_VALS = np.array([20.0, 30.0, 50.0, 80.0])
P_VALS = np.linspace(P_FBS_MIN, P_FBS_MAX, 8)
STEP = 40.0
X_VALS = np.arange(0, W + 1, STEP)
Y_VALS = np.arange(0, H + 1, STEP)
NX, NY = len(X_VALS), len(Y_VALS)
# MBS maps by (world x, world y, band row); band row 1 = coverage, 2 = capacity.
MBS_SITES = [(1000.0, 1000.0), (3500.0, 2200.0)]


def users_seed0(w=W, h=H, n=K_USERS):
    """MATLAB RandStream('mt19937ar','Seed',0) + randi([1,w]) then randi([1,h])."""
    rs = np.random.RandomState(5489)          # MATLAB maps twister seed 0 to 5489
    ux = np.ceil(rs.random_sample(n) * w)
    uy = np.ceil(rs.random_sample(n) * h)
    return np.c_[ux, uy]


def sample_nearest_h5(arr, users):
    """MATLAB sample_nearest(P, users) where arr is the h5py view of P (arr[j, i] == P(i, j))."""
    nx, ny = arr.shape[1], arr.shape[0]
    ix = np.clip(np.round(users[:, 0]).astype(int) + 1, 1, nx)
    iy = np.clip(np.round(users[:, 1]).astype(int) + 1, 1, ny)
    return arr[iy - 1, ix - 1].astype(np.float64)


class WorldB:
    def __init__(self, root, power_law="auto"):
        self.users = users_seed0()
        self.mbs = {}
        self.loss_gain = 10.0 ** (-loss_db() / 10.0)      # building loss on every received signal; 1 when off
        for f in (glob.glob(os.path.join(root, "cache_mbs_maps", "*.mat"))
                  + glob.glob(os.path.join(root, "cache_exhaustive", "*.mat"))):
            if os.path.basename(f).startswith("fbs"):     # FBS slices, not macro maps
                continue
            with h5py.File(f, "r") as h:
                if h["map"].shape != (H + 1, W + 1):      # skips maps from before the 2026-12-24 fix, cut off at x = H
                    continue
                m = h["meta"]
                gx, gy = float(np.array(m["x"]).ravel()[0]), float(np.array(m["y"]).ravel()[0])
                band = int(np.array(m["band"]).ravel()[0])
                site = (gy, gx)                       # legacy x<->y swap in mbs_params
                p_map = float(np.array(m["power"]).ravel()[0])   # dBm used for this saved map
                gain = self.loss_gain * 10.0 ** ((P_M - p_map) / 10.0)
                self.mbs[(site, band)] = gain * sample_nearest_h5(np.array(h["map"]), self.users)
        assert len(self.mbs) == 4, f"expected 4 world-B MBS maps, found {len(self.mbs)} (rerun ga_exhaustive_1fbs2mbs.m if they predate the map fix)"
        self.cov = np.stack([self.mbs[(s, 1)] for s in MBS_SITES])      # [2, U]
        self.cap = np.stack([self.mbs[(s, 2)] for s in MBS_SITES])      # [2, U]
        self.fbs = np.zeros((len(Z_VALS), NX * NY, K_USERS), dtype=np.float32)
        for zi, z in enumerate(Z_VALS):
            f = os.path.join(root, "cache_exhaustive", f"fbs2_101x76_step40_ref10.50_u1000_z{int(z):03d}.mat")
            with h5py.File(f, "r") as h:
                self.fbs[zi] = np.array(h["sliceP"]).T                    # [G, U], g = ix + NX*iy
        self.power_law = power_law
        self.scale = None

    def set_power_law(self, law):
        self.power_law = law
        self.scale = (lambda p: self.loss_gain * 10.0 ** ((np.asarray(p) - P_REF) / 10.0)) if law == "dbm" else \
                     (lambda p: self.loss_gain * np.asarray(p) / P_REF)

    @staticmethod
    def cell(x, y):
        ix = np.clip(np.rint(np.asarray(x) / STEP).astype(int), 0, NX - 1)
        iy = np.clip(np.rint(np.asarray(y) / STEP).astype(int), 0, NY - 1)
        return ix + NX * iy

    @staticmethod
    def zidx(z):
        return np.abs(np.asarray(z)[..., None] - Z_VALS).argmin(-1)

    def fbs_power_at_users(self, g, zi, p):
        """[N, U] received power of N FBSs (all on) at transmit powers p."""
        return self.fbs[zi, g, :].astype(np.float64) * self.scale(p)[:, None]

    def evaluate(self, S_fbs, caps):
        """S_fbs: [B, N, U] FBS received powers (0 for off FBSs); caps: [B, 2] 0/1.

        Returns dict of [B] arrays: users, fbs_users, cov_users, cap_users.
        """
        S_fbs = np.asarray(S_fbs, dtype=np.float64)
        caps = np.asarray(caps, dtype=np.float64)
        B, N, U = S_fbs.shape
        tot0 = NOISE + S_fbs.sum(1) + self.cov.sum(0)[None, :]                 # [B, U]
        with np.errstate(divide="ignore", invalid="ignore"):
            best = np.full((B, U), -np.inf)
            tier = np.zeros((B, U), dtype=np.int8)
            for k in range(N):
                c = 10 * np.log10(S_fbs[:, k, :] / (tot0 - S_fbs[:, k, :]))
                m = c > best
                best[m], tier[m] = c[m], 1
            band1 = NOISE + caps @ self.cap                                      # [B, U]
            for j in range(2):
                c = 10 * np.log10(self.cov[j][None, :] / (tot0 - self.cov[j][None, :]))
                m = c > best
                best[m], tier[m] = c[m], 2
                c = 10 * np.log10(self.cap[j][None, :] / (band1 - self.cap[j][None, :]))
                c = np.where(caps[:, j:j + 1] > 0, c, -np.inf)
                m = c > best
                best[m], tier[m] = c[m], 3
        conn = best >= THR_DB
        return dict(users=conn.sum(1), fbs_users=(conn & (tier == 1)).sum(1),
                    cov_users=(conn & (tier == 2)).sum(1), cap_users=(conn & (tier == 3)).sum(1))
