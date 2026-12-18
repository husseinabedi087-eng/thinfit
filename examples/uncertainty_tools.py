"""Helpers for the identifiability and uncertainty study (revision step 6).

Reduced-parameter wrapper for profile likelihoods, Fisher (curvature) covariances for Poisson and
Gaussian data, profile intervals with flags, percentile intervals, coverage, clustering of
multi-start end points, peak ordering by 2-theta, one-way intraclass correlation and design
effect, a fixed quantile rule for choosing seeds, and the per-task random streams.
"""
import numpy as np
from scipy.optimize import least_squares

from thinfit.optimizers import Problem, BudgetExhausted

LEVEL68, LEVEL95 = 1.0, 3.84  # profile thresholds: chi2(1) quantiles 0.683 and 0.95


# ------------------------------------------------------------------ streams
def task_seeds(*key):
    """(data seed, optimizer seed): the two children of SeedSequence(key), key = ints."""
    return tuple(np.random.SeedSequence([int(k) for k in key]).spawn(2))


# ------------------------------------------------------------------ reduced model
class ReducedModel:
    """The model with parameter `index` fixed at `value`; looks like a model to `Problem`."""

    def __init__(self, model, index, value):
        self.full, self.index, self.value = model, int(index), float(value)
        keep = np.ones(model.dim, bool)
        keep[self.index] = False
        self.keep = keep
        self.lower, self.upper = model.lower[keep], model.upper[keep]
        self.dim = model.dim - 1
        self.y = model.y

    def expand(self, p):
        out = np.empty(self.full.dim)
        out[self.keep] = p
        out[self.index] = self.value
        return out

    def reduce(self, p):
        return np.asarray(p, float)[self.keep]

    def residuals(self, p):
        return self.full.residuals(self.expand(p))

    def objective(self, p):
        r = self.residuals(p)
        return float(r @ r)


class OrderedReducedModel(ReducedModel):
    """ReducedModel for a peak pair whose fixed width belongs to the peak of 2-theta class `cls`
    (0 = low angle, 1 = high angle). Before the model is evaluated, the two positions are swapped
    whenever the fixed-width peak is on the wrong side, so every point satisfies the 2-theta
    labelling and the objective stays continuous where the positions meet."""

    def __init__(self, model, slot, value, cls):
        super().__init__(model, 2 + model.per_peak * slot, value)
        self.slot, self.cls = int(slot), int(cls)
        self.i_fix, self.i_oth = model.per_peak * self.slot, model.per_peak * (1 - self.slot)

    def expand(self, p):
        out = super().expand(p)
        a, b = out[self.i_fix], out[self.i_oth]
        if (self.cls == 0 and a > b) or (self.cls == 1 and a < b):
            out[self.i_fix], out[self.i_oth] = b, a
        return out


class RunTracker(Problem):
    """Problem that also remembers the best point of the current TRF run."""

    def new_run(self):
        self.run_f, self.run_u = np.inf, None

    def _track(self, u, f):
        super()._track(u, f)
        if f < getattr(self, "run_f", np.inf):
            self.run_f, self.run_u = f, np.array(u, float)


def trf_runs(model, starts, budget, rng=None, max_random=None):
    """TRF from each start (physical units), then from uniform random points until `budget`
    evaluations are used (or `max_random` random starts). Returns a list of (f, x) end points,
    one per run (a run cut by the budget gives its best point so far)."""
    prob = RunTracker(model, budget)
    ends = []

    def one(u0):
        prob.new_run()
        try:
            least_squares(prob.r, np.clip(u0, 0, 1), bounds=(0.0, 1.0), method="trf", x_scale="jac",
                          max_nfev=prob.max_evals, ftol=1e-12, xtol=1e-12, gtol=1e-12)
        finally:
            if prob.run_u is not None:
                ends.append((prob.run_f, prob.decode(prob.run_u)))
    try:
        for x in starts:
            one((np.asarray(x, float) - prob.lo) / (prob.hi - prob.lo))
        k = 0
        while rng is not None and (max_random is None or k < max_random):
            one(rng.random(prob.dim))
            k += 1
    except BudgetExhausted:
        pass
    return ends


def polish(model, x, max_nfev=3000):
    """Best point of one TRF run started at x (physical units)."""
    ends = trf_runs(model, [x], max_nfev)
    return min(ends, key=lambda e: e[0]) if ends else (model.objective(x), np.asarray(x, float))


# ------------------------------------------------------------------ ordering
def sort_pair(model, x):
    """Peak parameters [x0, h, fwhm, eta] of every peak in 2-theta order, plus the background:
    the label-switching rule (the low-angle peak is PbS(400))."""
    pk = model.peak_params(x)
    order = np.argsort(pk[:, 0], kind="stable")
    _, _, bg = model.split(x)
    return pk[order], np.asarray(bg, float), bool(order[0] != 0)


# ------------------------------------------------------------------ Fisher
def _jacobian(fun, x, lo, hi, rel=1e-5):
    """Central differences of fun (vector) at x; one-sided at a bound."""
    x = np.asarray(x, float)
    f0 = fun(x)
    J = np.empty((f0.size, x.size))
    for j in range(x.size):
        h = rel * max(hi[j] - lo[j], 1e-12)
        a, b = max(x[j] - h, lo[j]), min(x[j] + h, hi[j])
        xa, xb = x.copy(), x.copy()
        xa[j], xb[j] = a, b
        J[:, j] = (fun(xb) - fun(xa)) / (b - a)
    return J


def at_bounds(x, lo, hi, tol=1e-6):
    span = np.maximum(hi - lo, 1e-300)
    return ((x - lo) / span < tol) | ((hi - x) / span < tol)


def _invert(info, free):
    """Covariance of the free parameters; parameters at a bound are held fixed (zero variance)."""
    n = info.shape[0]
    cov = np.full((n, n), np.nan)
    idx = np.flatnonzero(free)
    sub = info[np.ix_(idx, idx)]
    try:
        c = np.linalg.inv(sub)
        ok = np.all(np.isfinite(c)) and np.all(np.diag(c) > 0)
    except np.linalg.LinAlgError:
        ok = False
    if not ok:
        c = np.linalg.pinv(sub)
    cov[np.ix_(idx, idx)] = c
    for j in np.flatnonzero(~free):
        cov[j, :] = 0.0
        cov[:, j] = 0.0
    cond = float(np.linalg.cond(sub)) if sub.size else np.nan
    return cov, cond, ok


def fisher_poisson(model, x):
    """Expected Fisher information of Poisson counts, I = J' diag(1/mu) J, J = d mu / d theta,
    inverted over the parameters not at a bound. Returns (cov, at_bound mask, condition number, ok)."""
    x = np.asarray(x, float)
    fixed = at_bounds(x, model.lower, model.upper)
    J = _jacobian(model.simulate, x, model.lower, model.upper)
    mu = np.maximum(model.simulate(x), 1e-6)
    info = J.T @ (J / mu[:, None])
    cov, cond, ok = _invert(info, ~fixed)
    return cov, fixed, cond, ok


def fisher_gaussian(model, x):
    """Gauss-Newton covariance (J'J)^-1 of residuals already scaled by a known sigma."""
    x = np.asarray(x, float)
    fixed = at_bounds(x, model.lower, model.upper)
    J = _jacobian(model.residuals, x, model.lower, model.upper)
    cov, cond, ok = _invert(J.T @ J, ~fixed)
    return cov, fixed, cond, ok


def corr_from_cov(cov):
    sd = np.sqrt(np.clip(np.diag(cov), 0, None))
    with np.errstate(invalid="ignore", divide="ignore"):
        return cov / np.outer(sd, sd)


def fisher_interval(value, var, z=1.96):
    sd = np.sqrt(var) if np.isfinite(var) and var >= 0 else np.nan
    return value - z * sd, value + z * sd


# ------------------------------------------------------------------ profiles
def profile_grid(center, lo, hi, n=25, factor=10.0):
    """n distinct points from max(lo, center/factor) to min(hi, center*factor), including the
    center, denser near it: log offsets span_side * (k / n_side)^2. The points are shared between
    the two sides in proportion to their log spans (none on a side whose span is zero, i.e. when
    the center sits at a bound)."""
    center = float(np.clip(center, lo, hi))
    left = np.log(center / max(lo, center / factor))
    right = np.log(min(hi, center * factor) / center)
    tot = left + right
    if tot <= 0:
        return np.full(n, center)
    n_l = int(round((n - 1) * left / tot))
    if left > 0 and right > 0:
        n_l = min(max(n_l, 3), n - 4)
    n_r = n - 1 - n_l
    g = [center * np.exp(-left * (k / n_l) ** 2) for k in range(n_l, 0, -1)] if n_l else []
    g += [center] + [center * np.exp(right * (k / n_r) ** 2) for k in range(1, n_r + 1)]
    return np.clip(np.array(g), lo, hi)


def profile_interval(grid, dev, level):
    """Hull of {theta: delta(theta) <= level}, delta = dev - min(dev), interpolating sqrt(delta)
    linearly between grid points (exact for a quadratic profile).

    Returns (lo, hi, open_lo, open_hi): an end is open when the profile has not risen above
    `level` by the end of the grid (lo/hi are then the grid ends)."""
    g, d = np.asarray(grid, float), np.asarray(dev, float)
    ok = np.isfinite(d)
    g, d = g[ok], d[ok]
    order = np.argsort(g, kind="stable")
    g, d = g[order], d[order] - np.min(d)
    r, rl = np.sqrt(np.maximum(d, 0)), np.sqrt(level)
    inside = np.flatnonzero(d <= level)
    i0, i1 = inside[0], inside[-1]
    if i0 == 0:
        lo, open_lo = g[0], True
    else:
        a, b = r[i0 - 1], r[i0]
        lo, open_lo = g[i0 - 1] + (a - rl) / (a - b) * (g[i0] - g[i0 - 1]), False
    if i1 == len(g) - 1:
        hi, open_hi = g[-1], True
    else:
        a, b = r[i1], r[i1 + 1]
        hi, open_hi = g[i1] + (rl - a) / (b - a) * (g[i1 + 1] - g[i1]), False
    return float(lo), float(hi), open_lo, open_hi


def profile_flags(grid, dev, bound_lo, bound_hi, level=LEVEL95, rise=1.0):
    """Flags of a profile: flat (never rises by 1 above its minimum), multimodal (a second local
    minimum with delta <= level, separated from the global one by a rise of at least `rise`),
    open at a bound (the 95 % set reaches a parameter bound) or open in the grid (reaches the end
    of the grid inside the bounds)."""
    g, d = np.asarray(grid, float), np.asarray(dev, float)
    order = np.argsort(g)
    g, d = g[order], d[order] - np.nanmin(d)
    flat = bool(np.nanmax(d) < 1.0)
    # local minima in grid order (plateaus count once)
    mins = [i for i in range(len(d)) if (i == 0 or d[i] < d[i - 1]) and (i == len(d) - 1 or d[i] <= d[i + 1])]
    multimodal = False
    gi = int(np.nanargmin(d))
    for i in mins:
        if i == gi or d[i] > level:
            continue
        a, b = sorted((i, gi))
        if np.nanmax(d[a:b + 1]) - max(d[i], d[gi]) >= rise:
            multimodal = True
    lo, hi, open_lo, open_hi = profile_interval(g, d, level)
    tol = 1e-9 * max(bound_hi - bound_lo, 1.0)
    at_bound = (open_lo and g[0] <= bound_lo + tol) or (open_hi and g[-1] >= bound_hi - tol)
    open_grid = (open_lo or open_hi) and not at_bound
    return dict(flat=flat, multimodal=multimodal, open_at_bound=bool(at_bound), open_in_grid=bool(open_grid))


# ------------------------------------------------------------------ bootstrap summaries
def percentile_interval(samples, level=0.95):
    s = np.asarray(samples, float)
    s = s[np.isfinite(s)]
    if s.size == 0:
        return np.nan, np.nan
    a = 100 * (1 - level) / 2
    return float(np.percentile(s, a)), float(np.percentile(s, 100 - a))


def covers(lo, hi, truth):
    return bool(np.isfinite(lo) and np.isfinite(hi) and lo <= truth <= hi)


def wilson(k, n, z=1.96):
    """Wilson score interval of a proportion k/n."""
    if n == 0:
        return np.nan, np.nan
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return float(c - h), float(c + h)


# ------------------------------------------------------------------ distinct solutions
def cluster_widths(F, W, delta, rel_tol=0.05, f_best=None):
    """Clusters of end points within `delta` of the best: an end point joins the first cluster
    (ordered by objective) whose representative has every width within rel_tol; otherwise it
    starts a new one. F: objectives (n,), W: widths in 2-theta order (n, k).
    Returns a list of (f, widths, count) per cluster, best first."""
    F, W = np.asarray(F, float), np.asarray(W, float)
    fb = np.nanmin(F) if f_best is None else min(f_best, np.nanmin(F))
    sel = np.flatnonzero(F - fb <= delta)
    sel = sel[np.argsort(F[sel])]
    reps = []
    for i in sel:
        for r in reps:
            if np.all(np.abs(W[i] - r[1]) <= rel_tol * r[1]):
                r[2] += 1
                break
        else:
            reps.append([F[i], W[i].copy(), 1])
    return [(float(f), w, n) for f, w, n in reps]


# ------------------------------------------------------------------ clustering of replicates
def icc_oneway(values, groups):
    """One-way random-effects intraclass correlation ICC(1) with its ANOVA components.

    Returns dict(icc, msb, msw, var_between, var_within, k (groups), m (mean group size))."""
    v = np.asarray(values, float)
    g = np.asarray(groups)
    ok = np.isfinite(v)
    v, g = v[ok], g[ok]
    labels = np.unique(g)
    k, n = len(labels), len(v)
    sizes = np.array([np.sum(g == u) for u in labels])
    means = np.array([v[g == u].mean() for u in labels])
    grand = v.mean()
    ssb = float(np.sum(sizes * (means - grand) ** 2))
    ssw = float(sum(np.sum((v[g == u] - m) ** 2) for u, m in zip(labels, means)))
    msb, msw = ssb / max(k - 1, 1), ssw / max(n - k, 1)
    m0 = (n - np.sum(sizes ** 2) / n) / max(k - 1, 1)  # unbalanced-design group size
    var_b = max((msb - msw) / m0, 0.0)
    icc = var_b / (var_b + msw) if var_b + msw > 0 else np.nan
    return dict(icc=float(icc), msb=msb, msw=msw, var_between=var_b, var_within=msw, k=k, m=float(m0))


def design_effect(icc, m):
    """Kish design effect 1 + (m - 1) ICC for clusters of size m."""
    return 1.0 + (m - 1.0) * icc


def effective_n(n, icc, m):
    return n / design_effect(icc, m)


# ------------------------------------------------------------------ seed choice
def seeds_by_quantile(errors, quantiles=(0.5, 0.1, 0.3, 0.7, 0.9)):
    """Seeds whose error has the rank nearest each quantile (lower rank on ties; no repeats).

    errors: {seed: error}. The first quantile 0.5 gives the median-error seed (lower median)."""
    items = sorted(errors.items(), key=lambda kv: (kv[1], kv[0]))
    n, out = len(items), []
    for q in quantiles[:n]:
        r = int(np.floor(q * (n - 1)))
        free = [i for i in range(n) if items[i][0] not in out]
        r = min(free, key=lambda i: (abs(i - r), i))  # nearest unused rank, lower on ties
        out.append(items[r][0])
    return out
