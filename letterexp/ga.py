"""Two GA variants with identical selection, elitism and budget.

std  Line-by-line port of the MATLAB GA (optimizeBaseStation.m, selectParents.m,
     crossover_blend.m, mutate.m, initializePopulation_uniform.m): chromosome per
     FBS [x, y, z, P, status] (+ one capacity bit per macro); elitism of 1;
     size-3 tournament; BLX-0.5 crossover with prob pc (binary genes: copy if
     equal, else complementary random); block mutation with prob pm (Gaussian on
     the continuous genes, sigma = scale * range, reflected) that also flips the
     status bit; capacity bits flipped with prob pm; result = best individual of
     any evaluated generation.
pos  (tiebreak=True adds plateau-aware selection: individuals with equal J,
     typically all "FBS off" because their positions are useless, are ordered
     by J_on, the best cost they would reach with every FBS on. The returned
     solution is still the best by J alone.)
pos  Same loop on positions only (x, y, z per FBS). Each individual is scored by
     its exact best choice of FBS power levels / on-off states and carrier
     pattern, which costs no extra channel maps because received power scales
     with transmit power and on/off is arithmetic on the cached maps.
"""
import numpy as np


def _rank_key(r, tiebreak):
    """Selection order: J first; with tiebreak, equal J is ordered by J_on (best J with all FBSs on)."""
    if not tiebreak:
        return r["J"]
    order = np.lexsort((r["J_on"], r["J"]))          # ascending, primary = J
    key = np.empty(len(order))
    key[order] = np.arange(len(order))
    return key


def _tournament(rng, fit, k=3):
    cand = rng.permutation(len(fit))[:k]
    return cand[int(np.argmax(fit[cand]))]


def _reflect(v, lo, hi):
    for _ in range(50):
        over, under = v > hi, v < lo
        if not (over.any() or under.any()):
            break
        v = np.where(over, 2 * hi - v, v)
        v = np.where(under, 2 * lo - v, v)
    return np.clip(v, lo, hi)


def run(problem, delta, seed, variant="std", tiebreak=False, pop=15, gens=20, pc=0.3, pm=0.8, scale=0.2, alpha=0.5):
    rng = np.random.default_rng(seed)
    nf, nm = problem.nf, problem.nm
    B = problem.bounds
    cont = 4 if variant == "std" else 3
    blk = 5 if variant == "std" else 3
    lo = np.tile(B[:cont, 0], nf)
    hi = np.tile(B[:cont, 1], nf)
    L = blk * nf + (nm if variant == "std" else 0)

    # initialization (uniform continuous, fair-coin binaries)
    P = np.zeros((pop, L))
    for f in range(nf):
        s = f * blk
        P[:, s:s + cont] = B[:cont, 0] + (B[:cont, 1] - B[:cont, 0]) * rng.random((pop, cont))
        if variant == "std":
            P[:, s + 4] = rng.integers(0, 2, pop)
    if variant == "std":
        P[:, blk * nf:] = rng.integers(0, 2, (pop, nm))

    def evaluate(Pop):
        if variant == "std":
            r = problem.eval_std(Pop)
            from letterexp.problems import cost
            r["J"] = cost(r["users"], r["power"], problem.p_n, delta)
        else:
            r = problem.eval_pos(Pop[:, :blk * nf], delta)
        return r

    best = None
    evals = 0
    for _ in range(gens):
        r = evaluate(P)
        evals += pop
        fit = _rank_key(r, tiebreak and variant == "pos")
        b = int(np.argmax(fit))
        if best is None or r["J"][b] > best["J"]:
            best = {k: (v[b].item() if hasattr(v[b], "item") else v[b]) for k, v in r.items()}
            best["genome"] = P[b].copy()
        new = [P[b].copy()]
        for _i in range(1, pop):
            p1 = P[_tournament(rng, fit)].copy()
            p2 = P[_tournament(rng, fit)].copy()
            c1 = p1.copy()
            if rng.random() < pc:
                for f in range(nf):
                    s = f * blk
                    g = (1 + 2 * alpha) * rng.random(cont) - alpha
                    c1[s:s + cont] = (1 - g) * p1[s:s + cont] + g * p2[s:s + cont]
                    if variant == "std":
                        if p1[s + 4] != p2[s + 4]:
                            c1[s + 4] = rng.integers(0, 2)
                c1[:blk * nf] = c1[:blk * nf]
                for f in range(nf):
                    s = f * blk
                    c1[s:s + cont] = np.clip(c1[s:s + cont], B[:cont, 0], B[:cont, 1])
                if variant == "std":
                    for j in range(nm):
                        m = blk * nf + j
                        a, bb = round(p1[m]), round(p2[m])
                        c1[m] = a if a == bb else rng.integers(0, 2)
            for f in range(nf):                       # block mutation
                if rng.random() < pm:
                    s = f * blk
                    rngs = B[:cont, 1] - B[:cont, 0]
                    v = c1[s:s + cont] + scale * rngs * rng.standard_normal(cont)
                    c1[s:s + cont] = _reflect(v, B[:cont, 0], B[:cont, 1])
                    if variant == "std":
                        c1[s + 4] = 1 - c1[s + 4]
            if variant == "std":
                for j in range(nm):
                    if rng.random() < pm:
                        m = blk * nf + j
                        c1[m] = 1 - round(c1[m])
            new.append(c1)
        P = np.array(new)
    best["evals"] = evals
    best["map_evals"] = evals * nf
    return best
