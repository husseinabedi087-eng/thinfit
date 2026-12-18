"""Helpers for the measured-data case studies (JAP revision, step 4 of the reviewer plan).

No ground truth exists for measured data, so these helpers support method disagreement,
bootstrap intervals and the misfit test rather than errors against a truth:

  load_*                   readers for data/measured/ (treated as untrusted input: numbers only)
  fit_ms                   bounded TRF from a given start (optional), then multi-start TRF until the
                           evaluation budget is spent (the paper's MS-TRF); returns the best fit
  multistart_solutions     end points of independent TRF runs from random starts
  distinct_solutions       solutions within delta of the best objective that differ in parameters
  flat_region_sigma        noise SD from the residuals of a low-order polynomial on a peak-free region
  poisson_resample, wild_resample   parametric (Poisson) and wild (Rademacher) bootstrap data
  interval95               2.5 and 97.5 percentiles
  alpha_from_absorbance    alpha (cm^-1) = ln(10) A / d
  edge_window              fit window for an absorption edge: [e_lo, first maximum of the smoothed A]
  replicate_seeds          independent data / optimizer streams per (case, replicate)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
from thinfit.optimizers import Problem, BudgetExhausted, _trf_from, _multistart_trf  # noqa: E402

UP_XLSX = os.path.join(ROOT, "data", "measured", "up_zno_er_yb", "Ahmed_datasets_2023.xlsx")
INALN = os.path.join(ROOT, "data", "measured", "mendeley_inaln")
LN10 = np.log(10.0)


# ------------------------------------------------------------------ data
_WB = {}


def _workbook():
    if "up" not in _WB:
        from xlsx_read import read_xlsx
        _WB["up"] = read_xlsx(UP_XLSX)
    return _WB["up"]


def _sorted(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    o = np.argsort(x)
    return x[o], y[o]


def load_up_sheet(sheet, cx=0, cy=1):
    from xlsx_read import numeric_block
    return _sorted(*numeric_block(_workbook()[sheet], cx, cy))


def load_inaln_xy(name):
    d = np.loadtxt(os.path.join(INALN, f"{name}.xy"), comments="#")
    return _sorted(d[:, 0], d[:, 1])


def load_inaln_uvvis(xlsx_name):
    from xlsx_read import read_xlsx, numeric_block
    wb = read_xlsx(os.path.join(INALN, xlsx_name))
    return _sorted(*numeric_block(wb[list(wb)[0]], 0, 1))


def load_inaln_parameters():
    import pandas as pd
    return pd.read_csv(os.path.join(INALN, "InAlN_parameters.csv"), encoding="utf-8-sig")


# ------------------------------------------------------------------ fitting
class _Res:
    def __init__(self, x, f, evals, u):
        self.x, self.f, self.evals, self.u = x, f, evals, u


def fit_ms(model, budget, seed, x_start=None):
    """Best fit from TRF started at x_start (physical units; optional), then multi-start TRF from
    uniform random points until `budget` evaluations are used (every objective/residual call counts)."""
    prob = Problem(model, budget)
    rng = np.random.default_rng(seed)
    try:
        if x_start is not None:
            u0 = (np.asarray(x_start, float) - prob.lo) / (prob.hi - prob.lo)
            _trf_from(prob, np.clip(u0, 0.0, 1.0))
        _multistart_trf(prob, rng)
    except BudgetExhausted:
        pass
    return _Res(prob.decode(prob.best_u), prob.best_f, prob.evals, prob.best_u)


def multistart_solutions(model, n_starts, seed, max_nfev=3000):
    """(F, U, X): objective, unit-cube and physical end point of n_starts independent TRF runs."""
    rng = np.random.default_rng(seed)
    F, U = [], []
    for _ in range(n_starts):
        prob = Problem(model, max_nfev)
        try:
            _trf_from(prob, rng.random(prob.dim))
        except BudgetExhausted:
            pass
        F.append(prob.best_f)
        U.append(prob.best_u)
    U = np.array(U)
    X = np.array([model.lower + u * (model.upper - model.lower) for u in U])
    return np.array(F), U, X


def distinct_solutions(F, U, delta=1.0, tol=1e-3):
    """Indices (best first) of solutions with F <= min(F) + delta that are pairwise distinct:
    a solution joins an existing one if every unit-cube coordinate is within tol of it."""
    F, U = np.asarray(F, float), np.asarray(U, float)
    ok = np.flatnonzero(F <= F.min() + delta)
    ok = ok[np.argsort(F[ok], kind="stable")]
    keep = []
    for i in ok:
        if all(np.max(np.abs(U[i] - U[j])) > tol for j in keep):
            keep.append(int(i))
    return keep


def flat_region_sigma(x, y, lo, hi, order=2):
    """Noise SD on a peak-free region: residual SD of a degree-`order` polynomial fit on [lo, hi]."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    s = (x >= lo) & (x <= hi)
    if s.sum() <= order + 2:
        raise ValueError("too few points in the flat region")
    c = np.polyfit(x[s] - x[s].mean(), y[s], order)
    r = y[s] - np.polyval(c, x[s] - x[s].mean())
    return float(np.sqrt(np.sum(r * r) / (s.sum() - order - 1)))


# ------------------------------------------------------------------ bootstrap
def replicate_seeds(case_id, b):
    """(data seed, optimizer seed): the two children of SeedSequence([case_id, b])."""
    data, opt = np.random.SeedSequence([int(case_id), int(b)]).spawn(2)
    return data, opt


def poisson_resample(mu, seed):
    return np.random.default_rng(seed).poisson(np.clip(np.asarray(mu, float), 0.0, None)).astype(float)


def wild_resample(fit, resid, seed):
    """Wild bootstrap: fit + v_i * resid_i with Rademacher v_i (keeps heteroscedastic, local misfit)."""
    v = np.random.default_rng(seed).choice([-1.0, 1.0], size=len(resid))
    return np.asarray(fit, float) + v * np.asarray(resid, float)


def interval95(samples):
    s = np.asarray(samples, float)
    s = s[np.isfinite(s)]
    if not len(s):
        return np.nan, np.nan
    return float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))


# ------------------------------------------------------------------ optics
def alpha_from_absorbance(A, thickness_nm):
    """alpha (cm^-1) = ln(10) A / d for a film of thickness d (reflection neglected)."""
    return LN10 * np.asarray(A, float) / (float(thickness_nm) * 1e-7)


def edge_window(E, A, e_min=0.0, smooth_pts=51, a_max=4.0, frac=0.6, lo_frac=0.1):
    """Fit window (e_lo, e_hi) of an absorption edge from the smoothed absorbance A_s.

    e_hi: the first local maximum of A_s (where the edge turns into a plateau) that reaches
          frac x max(A_s), so that interference fringes in the transparent region are skipped;
    e_lo: the first energy where A_s reaches lo_frac x A_s(e_hi), which keeps the weakly
          absorbing, fringe-dominated region out of the fit.
    Points with A > a_max (saturation) and E < e_min are excluded before smoothing."""
    E, A = _sorted(E, A)
    ok = (E >= e_min) & (A <= a_max)
    E, A = E[ok], A[ok]
    k = np.ones(smooth_pts) / smooth_pts
    As = np.convolve(A, k, mode="valid")
    Ec = E[smooth_pts // 2: smooth_pts // 2 + len(As)]
    level = frac * As.max()
    i_hi = int(np.argmax(As))
    for i in range(1, len(As) - 1):
        if As[i] >= level and As[i] >= As[i - 1] and As[i] > As[i + 1]:
            i_hi = i
            break
    i_lo = int(np.flatnonzero(As[:i_hi + 1] >= lo_frac * As[i_hi])[0])
    return float(Ec[i_lo]), float(Ec[i_hi])


def bic_gaussian(rss, n, k):
    """BIC for Gaussian errors of unknown variance: n ln(RSS / n) + k ln n."""
    return float(n * np.log(rss / n) + k * np.log(n))
