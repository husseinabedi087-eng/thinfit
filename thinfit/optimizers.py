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


def _pso(prob, rng, swarm=40, w=0.7298, c1=1.49618, c2=1.49618, vmax=0.2):
    X = rng.random((swarm, prob.dim))
    V = rng.uniform(-vmax, vmax, (swarm, prob.dim))
    P, pf = X.copy(), np.array([prob.f(x) for x in X])
    g = P[np.argmin(pf)].copy()
    while True:
        r1, r2 = rng.random((2, swarm, prob.dim))
        V = np.clip(w * V + c1 * r1 * (P - X) + c2 * r2 * (g - X), -vmax, vmax)
        X = np.clip(X + V, 0.0, 1.0)
        for i in range(swarm):
            fx = prob.f(X[i])
            if fx < pf[i]:
                P[i], pf[i] = X[i].copy(), fx
        g = P[np.argmin(pf)].copy()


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
