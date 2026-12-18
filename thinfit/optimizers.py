"""Optimizers run under an identical function-evaluation budget.

Every algorithm searches the unit hypercube; `Problem` maps it to physical
bounds. Each call of the objective OR the residual vector counts as one
evaluation, including the finite-difference calls a least-squares solver makes,
so local and global methods are compared on equal cost.
"""
from dataclasses import dataclass, field
import time
import numpy as np
from scipy.optimize import least_squares


class BudgetExhausted(Exception):
    pass


class Problem:
    def __init__(self, model, max_evals):
        self.model = model
        self.lo, self.hi = model.lower, model.upper
        self.dim = model.dim
        self.max_evals = int(max_evals)
        self.evals = 0
        self.best_f = np.inf
        self.best_u = None
        self.history = []  # (evals, best_f) whenever best improves
        # bookkeeping only (no random draws, no evaluations): restarts and CMA-ES populations
        self.info = {"ms_trf_restarts": 0, "trf_runs": 0, "cma_popsizes": [], "cma_seeds": []}

    def decode(self, u):
        return self.lo + np.clip(u, 0.0, 1.0) * (self.hi - self.lo)

    def _count(self):
        if self.evals >= self.max_evals:
            raise BudgetExhausted
        self.evals += 1

    def _track(self, u, f):
        if f < self.best_f:
            self.best_f, self.best_u = f, np.array(u, float)
            self.history.append((self.evals, f))

    def f(self, u):
        self._count()
        val = self.model.objective(self.decode(u))
        if not np.isfinite(val):
            val = 1e300
        self._track(u, val)
        return val

    def r(self, u):
        self._count()
        res = self.model.residuals(self.decode(u))
        val = float(res @ res)
        if not np.isfinite(val):
            res = np.full_like(res, 1e150)
            val = 1e300
        self._track(u, val)
        return res


@dataclass
class Result:
    method: str
    x: np.ndarray
    f: float
    evals: int
    seconds: float
    history: list = field(repr=False)
    info: dict = field(default_factory=dict, repr=False)  # restarts, CMA-ES populations


def stream_seeds(k, independent_streams=True):
    """(data seed, optimizer seed) for replicate k.

    independent_streams=True: the two children of np.random.SeedSequence(k).spawn(2)
    (child 0 = data, child 1 = optimizer), so the data and the optimizer draw from
    independent streams. False: both are the integer k, the original behaviour, in which
    np.random.default_rng(k) gives the data and the optimizer the *same* stream (the first
    optimizer draws then equal the first data draws). Kept to reproduce earlier results.
    """
    if independent_streams:
        data, opt = np.random.SeedSequence(int(k)).spawn(2)
        return data, opt
    return int(k), int(k)


def _run(name, algo, model, max_evals, seed, **kw):
    prob = Problem(model, max_evals)
    rng = np.random.default_rng(seed)
    t0 = time.perf_counter()
    try:
        algo(prob, rng, **kw)
    except BudgetExhausted:
        pass
    return Result(name, prob.decode(prob.best_u), prob.best_f, prob.evals,
                  time.perf_counter() - t0, prob.history, prob.info)


# ----------------------------------------------------------------- local
def _trf_from(prob, u0):
    prob.info["trf_runs"] += 1
    least_squares(prob.r, u0, bounds=(0.0, 1.0), method="trf", x_scale="jac",
                  max_nfev=prob.max_evals, ftol=1e-12, xtol=1e-12, gtol=1e-12)


def _multistart_trf(prob, rng):
    while True:
        prob.info["ms_trf_restarts"] += 1  # counts every start, incl. the last one cut by the budget
        _trf_from(prob, rng.random(prob.dim))


# ----------------------------------------------------------------- global
def _random_search(prob, rng):
    while True:
        prob.f(rng.random(prob.dim))


def _de(prob, rng, pop=None, F=0.5, CR=0.9):
    """DE/rand/1/bin with bounce-back on the unit cube."""
    n = pop or int(np.clip(10 * prob.dim, 20, 100))
    X = rng.random((n, prob.dim))
    fit = np.array([prob.f(x) for x in X])
    while True:
        for i in range(n):
            a, b, c = X[rng.choice([j for j in range(n) if j != i], 3, replace=False)]
            v = a + F * (b - c)
            out = (v < 0) | (v > 1)
            v[out] = rng.uniform(0, 1, out.sum()) * np.where(v[out] < 0, a[out], 1 - a[out]) \
                + np.where(v[out] < 0, 0.0, a[out])
            mask = rng.random(prob.dim) < CR
            mask[rng.integers(prob.dim)] = True
            trial = np.where(mask, v, X[i])
            ft = prob.f(trial)
            if ft <= fit[i]:
                X[i], fit[i] = trial, ft


def _pso(prob, rng, swarm=40, w=0.7298, c1=1.49618, c2=1.49618, vmax=0.2, w_end=None):
    """Global-best PSO on the unit cube.

    Defaults: constriction-equivalent constant inertia w = 0.7298, c1 = c2 = 1.49618
    (Clerc & Kennedy 2002) and velocity clamp |v| <= vmax = 0.2 (20 % of the range).
    w_end: inertia decreases linearly from w to w_end over the iterations the budget allows
    (Shi & Eberhart 1998/1999; e.g. w = 0.9, w_end = 0.4, c1 = c2 = 2.0).
    vmax=None: no velocity clamp; initial velocities U(0 - x, 1 - x) as in SPSO 2011 (Clerc 2012)
    instead of U(-vmax, vmax). Positions are clipped to the cube in both cases.
    """
    X = rng.random((swarm, prob.dim))
    if vmax is None:
        V = rng.uniform(-X, 1.0 - X)
    else:
        V = rng.uniform(-vmax, vmax, (swarm, prob.dim))
    P, pf = X.copy(), np.array([prob.f(x) for x in X])
    g = P[np.argmin(pf)].copy()
    n_iter = max((prob.max_evals - swarm) // swarm, 1)  # iterations the budget allows
    t = 0
    while True:
        wt = w if w_end is None else w + (w_end - w) * min(t / max(n_iter - 1, 1), 1.0)
        r1, r2 = rng.random((2, swarm, prob.dim))
        V = wt * V + c1 * r1 * (P - X) + c2 * r2 * (g - X)
        if vmax is not None:
            V = np.clip(V, -vmax, vmax)
        X = np.clip(X + V, 0.0, 1.0)
        for i in range(swarm):
            fx = prob.f(X[i])
            if fx < pf[i]:
                P[i], pf[i] = X[i].copy(), fx
        g = P[np.argmin(pf)].copy()
        t += 1


def _gwo(prob, rng, pack=30, iters_hint=None):
    X = rng.random((pack, prob.dim))
    fit = np.array([prob.f(x) for x in X])
    total_iters = iters_hint or max(prob.max_evals // pack - 1, 1)
    t = 0
    while True:
        order = np.argsort(fit)
        alpha, beta, delta = X[order[0]], X[order[1]], X[order[2]]
        a = 2.0 * (1.0 - min(t / total_iters, 1.0))
        for i in range(pack):
            new = np.zeros(prob.dim)
            for leader in (alpha, beta, delta):
                A = 2 * a * rng.random(prob.dim) - a
                C = 2 * rng.random(prob.dim)
                new += leader - A * np.abs(C * leader - X[i])
            X[i] = np.clip(new / 3.0, 0.0, 1.0)
            fit[i] = prob.f(X[i])
        t += 1


# ----------------------------------------------------------------- L-SHADE
# Tanabe & Fukunaga, "Improving the search performance of SHADE using linear population size
# reduction", IEEE CEC 2014, pp. 1658-1665; SHADE: Tanabe & Fukunaga, IEEE CEC 2013.
# Published default settings: N_init = round(18 D), N_min = 4, |A| = round(2.6 N),
# p = 0.11, H = 6, memories initialised to 0.5.
LSHADE_DEFAULTS = dict(r_ninit=18.0, n_min=4, r_arc=2.6, p_best=0.11, H=6)


def _weighted_lehmer_mean(S, w):
    """Weighted Lehmer mean sum(w S^2) / sum(w S), used by L-SHADE for both M_F and M_CR."""
    S, w = np.asarray(S, float), np.asarray(w, float)
    return float(np.sum(w * S * S) / np.sum(w * S))


def _lshade_pop_size(nfe, max_nfe, n_init, n_min):
    """Linear population size reduction: round(((N_min - N_init) / MAX_NFE) * NFE + N_init)."""
    return int(round((n_min - n_init) / max_nfe * min(nfe, max_nfe) + n_init))


def _lshade_bound(v, x, lo=0.0, hi=1.0):
    """SHADE bound handling: a component outside [lo, hi] goes halfway between the bound and the parent."""
    v = np.where(v < lo, (lo + x) / 2.0, v)
    return np.where(v > hi, (hi + x) / 2.0, v)


def _lshade(prob, rng, r_ninit=18.0, n_min=4, r_arc=2.6, p_best=0.11, H=6):
    """L-SHADE: current-to-pbest/1/bin with an external archive, success-history parameter
    adaptation (H memory slots, weighted Lehmer means, terminal value for M_CR) and linear
    population size reduction from N_init to N_min over the evaluation budget."""
    D, max_nfe = prob.dim, prob.max_evals
    n_init = max(int(round(r_ninit * D)), n_min)
    N = n_init
    X = rng.random((N, D))
    fit = np.array([prob.f(x) for x in X])
    M_F, M_CR = np.full(H, 0.5), np.full(H, 0.5)  # NaN in M_CR stands for the terminal value
    A = np.empty((0, D))
    k = 0
    while True:
        r = rng.integers(0, H, N)
        cr = np.where(np.isnan(M_CR[r]), 0.0,
                      np.clip(rng.normal(np.nan_to_num(M_CR[r]), 0.1), 0.0, 1.0))
        F = np.empty(N)
        for i in range(N):  # Cauchy(M_F, 0.1); regenerate while <= 0, truncate at 1
            f_i = 0.0
            while f_i <= 0.0:
                f_i = M_F[r[i]] + 0.1 * np.tan(np.pi * (rng.random() - 0.5))
            F[i] = min(f_i, 1.0)
        n_p = max(int(round(p_best * N)), 2)
        order = np.argsort(fit)
        pool = np.vstack([X, A]) if len(A) else X
        U = np.empty_like(X)
        for i in range(N):
            pb = X[order[rng.integers(0, n_p)]]
            r1 = i
            while r1 == i:
                r1 = int(rng.integers(0, N))
            r2 = i
            while r2 == i or r2 == r1:
                r2 = int(rng.integers(0, len(pool)))
            v = X[i] + F[i] * (pb - X[i]) + F[i] * (X[r1] - pool[r2])
            v = _lshade_bound(v, X[i])
            mask = rng.random(D) <= cr[i]
            mask[rng.integers(D)] = True
            U[i] = np.where(mask, v, X[i])
        S_F, S_CR, dF, archived = [], [], [], []
        for i in range(N):
            fu = prob.f(U[i])
            if fu <= fit[i]:
                if fu < fit[i]:
                    archived.append(X[i].copy())
                    S_F.append(F[i])
                    S_CR.append(cr[i])
                    dF.append(fit[i] - fu)
                X[i], fit[i] = U[i], fu
        if archived:
            A = np.vstack([A] + [a[None] for a in archived])
        if S_F:
            w = np.asarray(dF) / np.sum(dF)
            M_F[k] = _weighted_lehmer_mean(S_F, w)
            if np.isnan(M_CR[k]) or max(S_CR) == 0.0:
                M_CR[k] = np.nan
            else:
                M_CR[k] = _weighted_lehmer_mean(S_CR, w)
            k = (k + 1) % H
        N_new = max(_lshade_pop_size(prob.evals, max_nfe, n_init, n_min), n_min)
        if N_new < N:  # drop the worst individuals
            keep = np.argsort(fit)[:N_new]
            X, fit, N = X[keep], fit[keep], N_new
        a_max = int(round(r_arc * N))
        if len(A) > a_max:  # archive kept at |A| <= round(r_arc N) by random deletion
            A = A[rng.choice(len(A), a_max, replace=False)]


def _cmaes(prob, rng, sigma0=0.3, popsize=None, legacy=False):
    """IPOP-CMA-ES (pycma) on the unit cube until the budget is spent.

    Each (re)start uses a uniform x0 from `rng` and doubles the population. pycma's own seed:
    legacy=True reuses the first seed for every restart (the original behaviour, kept to
    reproduce results/full); legacy=False draws a fresh seed from `rng` for every restart
    (the first draw is unchanged, so the first CMA-ES run is identical in both modes).
    """
    import cma
    opts = {"bounds": [0.0, 1.0], "seed": int(rng.integers(1, 2**31 - 1)),
            "verbose": -9, "maxfevals": prob.max_evals, "tolfun": 1e-14, "tolx": 1e-14}
    if popsize:
        opts["popsize"] = popsize
    first = True
    while True:  # restart with doubled population (IPOP) until the budget is spent
        if not first and not legacy:
            opts["seed"] = int(rng.integers(1, 2**31 - 1))
        first = False
        es = cma.CMAEvolutionStrategy(rng.random(prob.dim), sigma0, opts)
        prob.info["cma_popsizes"].append(int(es.popsize))  # one entry per (re)start
        prob.info["cma_seeds"].append(int(opts["seed"]))
        while not es.stop():
            sols = es.ask()
            es.tell(sols, [prob.f(s) for s in sols])
        opts["popsize"] = 2 * es.popsize


def _bipop_cmaes(prob, rng, sigma0=0.3, restarts=9):
    """BIPOP-CMA-ES (Hansen 2009) via pycma's built-in option: cma.fmin2(..., bipop=True).

    x0 is a callable drawing a uniform point from `rng` for every (re)start, as pycma
    recommends; restarts=9 large-population (IPOP) restarts as in Hansen (2009); other
    options as in _cmaes. If pycma stops before the budget is spent (restart limit reached),
    a new BIPOP call with a fresh seed continues until the budget is exhausted.
    """
    import cma
    seen = set()

    def note(es):  # callback, once per iteration: record each (re)start once
        if id(es) not in seen:
            seen.add(id(es))
            prob.info["cma_popsizes"].append(int(es.popsize))
            prob.info["cma_seeds"].append(int(es.opts["seed"]))
    prob.info["bipop_calls"] = 0
    while True:
        prob.info["bipop_calls"] += 1
        opts = {"bounds": [0.0, 1.0], "seed": int(rng.integers(1, 2**31 - 1)), "verbose": -9,
                "verb_log": 0, "verb_disp": 0, "maxfevals": prob.max_evals,
                "tolfun": 1e-14, "tolx": 1e-14}
        cma.fmin2(prob.f, lambda: rng.random(prob.dim), sigma0, opts, restarts=restarts,
                  bipop=True, callback=note)


def _hybrid(prob, rng, global_algo, global_share=0.8, legacy=False, **kw):
    """Global search on part of the budget, then bounded TRF from the best point.

    legacy=False: when that TRF run converges, the remaining budget goes to further TRF
    restarts from uniform random points (as in MS-TRF), so the method uses exactly its
    budget; the best point over everything is returned. legacy=True: stop after the first
    TRF run (the original behaviour, kept to reproduce results/full), which usually leaves
    part of the budget unused.
    """
    if global_algo is _cmaes:
        kw["legacy"] = legacy
    full = prob.max_evals
    prob.max_evals = int(global_share * full)
    try:
        global_algo(prob, rng, **kw)
    except BudgetExhausted:
        pass
    prob.max_evals = full
    _trf_from(prob, prob.best_u)
    if not legacy:
        _multistart_trf(prob, rng)  # runs until BudgetExhausted; counted as ms_trf_restarts


ALGORITHMS = {
    "Random": _random_search,
    "MS-TRF": _multistart_trf,
    "DE": _de,
    "PSO": _pso,
    "GWO": _gwo,
    "CMA-ES": _cmaes,
    "L-SHADE": _lshade,
    "BIPOP-CMA-ES": _bipop_cmaes,
}


def run(method, model, max_evals, seed=0, legacy=False, **kw):
    """Run `method` ("DE", "PSO", ... or "DE+TRF" for the hybrid) on `model`.

    seed: an int or a np.random.SeedSequence (e.g. the optimizer child of stream_seeds).
    legacy: True reproduces the original hybrids (stop after the first TRF run) and CMA-ES
    (one pycma seed for all IPOP restarts), as used for results/full; it has no effect on
    MS-TRF, DE, PSO or GWO.
    Result.info holds the MS-TRF restart count (for a non-legacy hybrid: the TRF restarts
    after the first local run), the number of TRF runs, and the CMA-ES population size and
    pycma seed of each (re)start; Result.evals is the number of evaluations used.
    """
    if method.endswith("+TRF"):
        base = ALGORITHMS[method[:-4]]
        return _run(method, _hybrid, model, max_evals, seed, global_algo=base, legacy=legacy, **kw)
    if ALGORITHMS[method] is _cmaes:
        kw["legacy"] = legacy
    return _run(method, ALGORITHMS[method], model, max_evals, seed, **kw)
