"""Search problems on the gridded worlds, shared by both GA variants.

A configuration is: per FBS a position (x, y, z), a power level and an on/off
state, plus one capacity-carrier bit per macro. Continuous genes are snapped to
the exhaustive grid before evaluation, so the GA searches exactly the space the
exhaustive run enumerated and its ground truth applies.

Cost (as coded in evaluatePopulation.m, w = 0, beta = 1):
    J = (U / K) * (1 - P_ctrl / P_n) ** delta
    P_ctrl = sum of active FBS powers + macro power * active capacity carriers, in mW
    P_n    = N_F * max FBS power + N_M * macro power, in mW
Power genes and levels are in dBm; they are converted before they are added.
"""
import itertools

import numpy as np

from letterexp.tables import Landscape, K_USERS, P_M, P_FBS_MIN, P_FBS_MAX, mw


def cost(users, power, p_n, delta):
    u = np.asarray(users, dtype=float) / K_USERS
    if delta == 0:
        return u
    return u * np.clip(1.0 - np.asarray(power, dtype=float) / p_n, 0.0, None) ** delta


class ProblemA:
    """World A (1 MBS), one FBS, evaluated by lookup in the exhaustive table."""

    def __init__(self, root):
        self.L = L = Landscape("A", root)
        self.nf, self.nm = 1, 1
        self.p_n = float(mw(P_FBS_MAX) + mw(P_M))
        self.xv, self.yv, self.zv, self.pv = L.x_vals, L.y_vals, L.z_vals, L.p_vals
        self.bounds = np.array([[0, 2000], [0, 1500], [20, 150], [P_FBS_MIN, P_FBS_MAX]], dtype=float)
        dense = np.zeros((len(self.xv), len(self.yv), len(self.zv), len(self.pv)), dtype=np.int64)
        for (x, y, z, p), c in L.index.items():
            dense[np.searchsorted(self.xv, x), np.searchsorted(self.yv, y),
                  np.searchsorted(self.zv, z), np.searchsorted(self.pv, p)] = c
        self.dense = dense

    def _cells(self, x, y, z):
        ix = np.clip(np.rint(x / 20.0).astype(int), 0, len(self.xv) - 1)
        iy = np.clip(np.rint(y / 20.0).astype(int), 0, len(self.yv) - 1)
        iz = np.abs(np.asarray(z)[..., None] - self.zv).argmin(-1)
        return ix, iy, iz

    def eval_std(self, pop):
        """pop: [B, 5 + 1] = x, y, z, P, status, cap."""
        ix, iy, iz = self._cells(pop[:, 0], pop[:, 1], pop[:, 2])
        ip = np.abs(pop[:, 3:4] - self.pv).argmin(-1)
        c = np.where(pop[:, 4] >= 0.5, self.dense[ix, iy, iz, ip], 0)
        k = (pop[:, 5] >= 0.5).astype(int)
        return dict(users=self.L.users[c, k], power=self.L.power[c, k],
                    n_fbs_on=(c > 0).astype(int), pattern=k, fbs_power=self.L.power[c, 0])

    def eval_pos(self, pos, delta):
        """pos: [B, 3]; exact inner choice of FBS power/on-off and carrier bit."""
        ix, iy, iz = self._cells(pos[:, 0], pos[:, 1], pos[:, 2])
        out = {k: [] for k in ("J", "users", "power", "n_fbs_on", "pattern", "fbs_power", "J_on")}
        for b in range(len(pos)):
            cs = np.r_[0, self.dense[ix[b], iy[b], iz[b], :]]
            U, P = self.L.users[cs, :], self.L.power[cs, :]
            J = cost(U, P, self.p_n, delta)
            i, k = np.unravel_index(np.argmax(J), J.shape)
            out["J"].append(J[i, k]); out["users"].append(U[i, k]); out["power"].append(P[i, k])
            out["n_fbs_on"].append(int(i > 0)); out["pattern"].append(k); out["fbs_power"].append(P[i, 0])
            out["J_on"].append(J[1:, :].max())
        return {k: np.asarray(v) for k, v in out.items()}

    def optimum(self, delta):
        J = self.L.J(delta)
        c, k = np.unravel_index(np.argmax(J), J.shape)
        return dict(J=float(J[c, k]), users=int(self.L.users[c, k]), power=float(self.L.power[c, k]),
                    n_fbs_on=int(c > 0), pattern=int(k))


class ProblemB:
    """World B (2 MBS), N_F FBSs, evaluated from cached maps (letterexp.worldb)."""

    def __init__(self, wb, nf, landscape=None):
        from letterexp import worldb as W
        self.W, self.wb, self.nf, self.nm = W, wb, nf, 2
        self.p_n = float(nf * mw(P_FBS_MAX) + 2 * mw(P_M))
        self.pv = W.P_VALS
        self.bounds = np.array([[0, W.W], [0, W.H], [W.Z_VALS[0], W.Z_VALS[-1]], [P_FBS_MIN, P_FBS_MAX]], dtype=float)
        self.patterns = [tuple(p) for p in itertools.product([0, 1], repeat=2)]
        self.L = landscape
        opts = [None] + list(range(len(self.pv)))                  # None = FBS off
        self.combos = list(itertools.product(opts, repeat=nf))

    def _base(self, x, y, z):
        g = self.W.WorldB.cell(x, y)
        zi = self.W.WorldB.zidx(z)
        return self.wb.fbs[zi, g, :].astype(np.float64)              # [nf, U]

    def eval_std(self, pop):
        B, nf = len(pop), self.nf
        S = np.zeros((B, nf, 1000))
        users_power = np.zeros(B)
        n_on = np.zeros(B, dtype=int)
        for b in range(B):
            blk = pop[b, :5 * nf].reshape(nf, 5)
            base = self._base(blk[:, 0], blk[:, 1], blk[:, 2])
            ip = np.abs(blk[:, 3:4] - self.pv).argmin(-1)
            on = blk[:, 4] >= 0.5
            S[b] = base * (self.wb.scale(self.pv[ip]) * on)[:, None]
            users_power[b] = (mw(self.pv[ip]) * on).sum()               # mW, off = 0
            n_on[b] = on.sum()
        caps = (pop[:, 5 * nf:5 * nf + 2] >= 0.5).astype(int)
        r = self.wb.evaluate(S, caps)
        pattern = caps[:, 0] * 2 + caps[:, 1]
        return dict(users=r["users"], power=users_power + mw(P_M) * caps.sum(1), n_fbs_on=n_on,
                    pattern=pattern, fbs_power=users_power)

    def eval_pos(self, pos, delta):
        nf = self.nf
        scale = self.wb.scale(self.pv)
        out = {k: [] for k in ("J", "users", "power", "n_fbs_on", "pattern", "fbs_power", "J_on")}
        caps = np.array(self.patterns)
        all_on = np.array([all(o is not None for o in c) for c in self.combos])
        for b in range(len(pos)):
            blk = pos[b].reshape(nf, 3)
            base = self._base(blk[:, 0], blk[:, 1], blk[:, 2])
            C = len(self.combos)
            S = np.zeros((C, nf, 1000))
            fp = np.zeros(C)
            for ci, combo in enumerate(self.combos):
                for k, o in enumerate(combo):
                    if o is not None:
                        S[ci, k] = base[k] * scale[o]
                        fp[ci] += mw(self.pv[o])
            S4 = np.repeat(S, 4, axis=0)
            cp = np.tile(caps, (C, 1))
            r = self.wb.evaluate(S4, cp)
            P = np.repeat(fp, 4) + mw(P_M) * cp.sum(1)
            J = cost(r["users"], P, self.p_n, delta)
            i = int(np.argmax(J))
            combo = self.combos[i // 4]
            out["J"].append(J[i]); out["users"].append(r["users"][i]); out["power"].append(P[i])
            out["n_fbs_on"].append(sum(o is not None for o in combo)); out["pattern"].append(i % 4)
            out["fbs_power"].append(fp[i // 4])
            out["J_on"].append(J[np.repeat(all_on, 4)].max())
        return {k: np.asarray(v) for k, v in out.items()}

    def optimum(self, delta):
        if self.L is None or self.nf != 1:
            return None
        J = self.L.J(delta)
        c, k = np.unravel_index(np.argmax(J), J.shape)
        return dict(J=float(J[c, k]), users=int(self.L.users[c, k]), power=float(self.L.power[c, k]),
                    n_fbs_on=int(c > 0), pattern=int(k))
