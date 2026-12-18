"""Unit tests of the step 6 helpers (examples/uncertainty_tools.py, uncertainty_runs.py)."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "examples"))
sys.path.insert(0, ROOT)
import uncertainty_tools as U  # noqa: E402
from thinfit import synth  # noqa: E402


class Line:
    """Tiny model y = a + b x with the attributes the helpers use."""

    def __init__(self, x, y, sigma=1.0, lower=(-10, -10), upper=(10, 10)):
        self.x, self.y, self.sigma = np.asarray(x, float), np.asarray(y, float), sigma
        self.lower, self.upper = np.array(lower, float), np.array(upper, float)
        self.dim = 2

    def simulate(self, p):
        return p[0] + p[1] * self.x

    def residuals(self, p):
        return (self.simulate(p) - self.y) / self.sigma

    def objective(self, p):
        r = self.residuals(p)
        return float(r @ r)


def pair(sep=1.0, seed=0):
    return synth.overlap_pair(separation_fwhm=sep, seed=seed, objective_type="deviance")


def test_task_seeds_deterministic_and_independent():
    a = U.task_seeds(61, 0, 3, 1)
    b = U.task_seeds(61, 0, 3, 1)
    assert [s.generate_state(2).tolist() for s in a] == [s.generate_state(2).tolist() for s in b]
    c = U.task_seeds(61, 0, 3, 2)
    assert a[0].generate_state(2).tolist() != c[0].generate_state(2).tolist()
    assert a[0].generate_state(2).tolist() != a[1].generate_state(2).tolist()


def test_reduced_model_roundtrip_and_residuals():
    model, truth, _ = pair()
    red = U.ReducedModel(model, 2, 0.25)
    assert red.dim == model.dim - 1 and len(red.lower) == red.dim
    full = red.expand(red.reduce(truth))
    assert full[2] == 0.25 and np.allclose(np.delete(full, 2), np.delete(truth, 2))
    assert np.allclose(red.residuals(red.reduce(truth)), model.residuals(full))


def test_ordered_reduced_model_keeps_fixed_peak_on_its_side():
    model, truth, _ = pair()
    x = truth.copy()
    x[0], x[4] = 62.8, 62.6          # slot 0 above slot 1
    red = U.OrderedReducedModel(model, 0, 0.3, 0)   # slot 0 fixed, must be the low-angle peak
    full = red.expand(red.reduce(x))
    assert full[0] == 62.6 and full[4] == 62.8 and full[2] == 0.3
    red1 = U.OrderedReducedModel(model, 0, 0.3, 1)  # must be the high-angle peak: no swap
    full1 = red1.expand(red1.reduce(x))
    assert full1[0] == 62.8 and full1[4] == 62.6
    # continuous where the positions meet
    x[0] = x[4] = 62.7
    assert red.objective(red.reduce(x)) == pytest.approx(red1.objective(red1.reduce(x)))


def test_trf_runs_and_polish():
    rng = np.random.default_rng(0)
    xg = np.linspace(0, 1, 20)
    m = Line(xg, 1.0 + 2.0 * xg + rng.normal(0, 0.01, 20), sigma=0.01)
    ends = U.trf_runs(m, [[0.0, 0.0]], 400, rng=np.random.default_rng(1), max_random=2)
    assert len(ends) == 3
    assert all(f == pytest.approx(ends[0][0], rel=1e-6) for f, _ in ends)
    f, x = U.polish(m, [0.0, 0.0])
    assert np.allclose(x, [1.0, 2.0], atol=0.02)


def test_sort_pair_orders_by_two_theta():
    model, truth, _ = pair()
    x = truth.copy()
    x[:4], x[4:8] = truth[4:8].copy(), truth[:4].copy()
    pk, bg, swapped = U.sort_pair(model, x)
    assert swapped and pk[0, 0] < pk[1, 0]
    assert np.allclose(pk, U.sort_pair(model, truth)[0])


def test_fisher_gaussian_matches_linear_regression():
    xg = np.linspace(0, 1, 30)
    m = Line(xg, 1 + 2 * xg, sigma=0.1)
    cov, fixed, cond, ok = U.fisher_gaussian(m, np.array([1.0, 2.0]))
    X = np.column_stack([np.ones_like(xg), xg])
    assert ok and not fixed.any()
    assert np.allclose(cov, 0.01 * np.linalg.inv(X.T @ X), rtol=1e-5)


def test_fisher_poisson_matches_analytic_information():
    xg = np.linspace(0, 1, 40)
    m = Line(xg, 50 + 20 * xg, lower=(0, 0), upper=(200, 200))
    p = np.array([50.0, 20.0])
    cov, fixed, cond, ok = U.fisher_poisson(m, p)
    X = np.column_stack([np.ones_like(xg), xg])
    info = X.T @ (X / (50 + 20 * xg)[:, None])
    assert np.allclose(cov, np.linalg.inv(info), rtol=1e-5)


def test_fisher_holds_parameters_at_bounds_fixed():
    xg = np.linspace(0, 1, 40)
    m = Line(xg, 50 + 20 * xg, lower=(0, 20), upper=(200, 200))
    cov, fixed, _, _ = U.fisher_poisson(m, np.array([50.0, 20.0]))
    assert fixed.tolist() == [False, True]
    assert cov[1, 1] == 0 and cov[0, 1] == 0 and cov[0, 0] > 0
    lo, hi = U.fisher_interval(1.0, 0.04)
    assert (lo, hi) == pytest.approx((1 - 1.96 * 0.2, 1 + 1.96 * 0.2))


def test_corr_from_cov():
    c = U.corr_from_cov(np.array([[4.0, 1.0], [1.0, 1.0]]))
    assert np.allclose(c, [[1, 0.5], [0.5, 1]])


def test_profile_grid_shape_and_bounds():
    g = U.profile_grid(0.2, 0.02, 1.5, n=25)
    assert len(g) == 25 and np.all(np.diff(g) > 0) and 0.2 in g
    assert g[0] == pytest.approx(0.02) and g[-1] == pytest.approx(1.5)
    d = np.diff(np.log(g))
    assert d[11] < d[5]                      # denser near the center
    gb = U.profile_grid(0.02, 0.02, 1.5, n=25)  # center at the lower bound
    assert len(gb) == 25 and gb[0] == 0.02 and np.all(np.diff(gb) > 0)


def test_profile_interval_exact_for_quadratic_profile():
    g = U.profile_grid(1.0, 0.1, 10.0, n=25)
    dev = ((g - 1.0) / 0.1) ** 2 + 100.0
    lo, hi, olo, ohi = U.profile_interval(g, dev, 3.84)
    assert (lo, hi) == pytest.approx((1 - 0.1 * np.sqrt(3.84), 1 + 0.1 * np.sqrt(3.84)), rel=1e-9)
    assert not olo and not ohi
    lo1, hi1, _, _ = U.profile_interval(g, dev, 1.0)
    assert (lo1, hi1) == pytest.approx((0.9, 1.1), rel=1e-9)


def test_profile_flags():
    g = np.linspace(0.1, 1.0, 25)
    flat = U.profile_flags(g, 0.5 * np.sin(g), 0.1, 1.0)
    assert flat["flat"] and flat["open_at_bound"]
    two = np.minimum((g - 0.3) ** 2, (g - 0.8) ** 2 + 0.002) * 400
    f2 = U.profile_flags(g, two, 0.02, 1.5)
    assert f2["multimodal"] and not f2["flat"]
    one = ((g - 0.5) / 0.05) ** 2
    f1 = U.profile_flags(g, one, 0.02, 1.5)
    assert not any(f1.values())
    open_grid = U.profile_flags(g, ((g - 0.5) / 0.5) ** 2, 0.02, 1.5)
    assert open_grid["open_in_grid"] and not open_grid["open_at_bound"]


def test_percentile_interval_covers_and_wilson():
    lo, hi = U.percentile_interval(np.arange(1001.0))
    assert (lo, hi) == pytest.approx((25.0, 975.0))
    assert np.isnan(U.percentile_interval([np.nan])[0])
    assert U.covers(0, 1, 0.5) and not U.covers(0, 1, 1.5) and not U.covers(np.nan, 1, 0.5)
    lo, hi = U.wilson(28, 30)
    assert lo == pytest.approx(0.787, abs=1e-3) and hi == pytest.approx(0.982, abs=1e-3)


def test_cluster_widths():
    F = np.array([10.0, 10.5, 10.6, 12.0, 30.0])
    W = np.array([[0.2, 0.2], [0.205, 0.198], [0.3, 0.1], [0.1, 0.3], [0.2, 0.2]])
    c1 = U.cluster_widths(F, W, 1.0)
    assert [n for _, _, n in c1] == [2, 1]
    c4 = U.cluster_widths(F, W, 3.84)
    assert len(c4) == 3 and c4[0][0] == 10.0


def test_icc_design_effect_effective_n():
    g = np.repeat(np.arange(5), 4)
    v = np.repeat([1.0, 2.0, 3.0, 4.0, 5.0], 4)
    assert U.icc_oneway(v, g)["icc"] == pytest.approx(1.0)
    v0 = np.tile([1.0, 2.0, 3.0, 4.0], 5)
    assert U.icc_oneway(v0, g)["icc"] == pytest.approx(0.0)
    rng = np.random.default_rng(3)
    gb = np.repeat(np.arange(400), 10)
    vb = rng.normal(0, 1, 400)[gb] + rng.normal(0, 1, 4000)
    assert U.icc_oneway(vb, gb)["icc"] == pytest.approx(0.5, abs=0.06)
    assert U.design_effect(0.5, 30) == pytest.approx(15.5)
    assert U.effective_n(30, 1.0, 30) == pytest.approx(1.0)
    assert U.effective_n(30, 0.0, 30) == pytest.approx(30.0)


def test_seeds_by_quantile():
    errors = {k: float(e) for k, e in enumerate([5, 1, 9, 3, 7, 2, 8, 4, 6, 0, 10])}
    chosen = U.seeds_by_quantile(errors)
    ranked = sorted(errors, key=errors.get)
    assert chosen[0] == ranked[5] and chosen == [ranked[5], ranked[1], ranked[3], ranked[7], ranked[9]]
    assert len(set(U.seeds_by_quantile({0: 1.0, 1: 1.0}, (0.5, 0.5)))) == 2


def test_runner_helpers():
    import uncertainty_runs as R
    rec = R._clean(dict(a=np.bool_(True), b=np.arange(3), c=[np.float64(1.5), np.int64(2)]))
    assert rec == dict(a=True, b=[0, 1, 2], c=[1.5, 2])
    assert R.s2_error(dict(phase=[[60, 1e-3, 0.4], [30, 2e-3, 0.6]], phase_true=[[60, 1e-3, 0.4], [30, 1e-3, 0.6]])) \
        == pytest.approx(1.0)
    base = dict(best_f=10.0, ms_f=[10.0, 10.2, 70.0], ms_peaks=[[[0, 0, 0.2, 0], [0, 0, 0.2, 0]]] * 2
                + [[[0, 0, 0.5, 0], [0, 0, 0.2, 0]]], ms_x=[[1.0], [2.0], [3.0]])
    assert R.ms_minima(base) == [[1.0]]
    m, t, _ = R.s1_data(1.0, 0)
    m2 = R.xrd_like(m, m.y + 1)
    assert m2.dim == m.dim and np.allclose(m2.y, m.y + 1) and m2.objective_type == "deviance"


# ------------------------------------------------------------------ analysis helpers
import pandas as pd  # noqa: E402
import analyze_uncertainty as AU  # noqa: E402


def test_frac_wilson_bounds_clipped():
    assert AU.frac(0, 30).startswith("0/30 [0–")
    assert AU.frac(30, 30).endswith("–100 %]")
    assert "-" not in AU.frac(0, 30).split("[")[1]


def _s8_frame():
    rows = []
    for sep in (0.5, 2.0):
        for pat in range(4):
            for rep in range(3):
                free_dev = 100.0 + pat + rep
                rows.append(dict(sep_factor=sep, pattern=pat, rep=rep, model="free pair", dev=free_dev,
                                 PbS_fwhm_fit=0.2 + 0.01 * pat, ZnO_fwhm_fit=0.2, recovered=(pat == 0)))
                rows.append(dict(sep_factor=sep, pattern=pat, rep=rep, model="Caglioti-constrained pair",
                                 dev=free_dev + 5.0 - (sep == 0.5 and pat == 3 and rep == 0) * 10.0,
                                 PbS_fwhm_fit=0.25, ZnO_fwhm_fit=0.18, recovered=False))
    return pd.DataFrame(rows)


def test_s8_quantities_pairs_by_pattern_and_rep():
    q = AU._s8_quantities(_s8_frame(), "pattern")
    assert len(q) == 2 * 4 * 3
    assert np.allclose(q.dev_diff[(q.sep_factor == 2.0)], 5.0)
    neg = q[q.dev_diff < 0]
    assert len(neg) == 1 and neg.iloc[0].pattern == 3 and neg.iloc[0].rep == 0
    # the widths are the free-pair ones, not the calibrated (constrained) widths
    assert np.allclose(q.ZnO_fwhm_fit, 0.2)


def test_s8_recovery_table_counts():
    d = _s8_frame()
    s8 = d[d.pattern == 0].copy()
    q = AU._s8_quantities(d, "pattern")
    t = AU.s8_recovery(d, s8, q).splitlines()
    assert len(t) == 2 + 2
    row05 = t[2].split(" | ")
    assert row05[1] == "3/3 [44–100 %]"           # Study 8 analogue: pattern 0 recovers in every rep
    assert row05[2].startswith("3/12")             # pooled over the four patterns
    assert row05[3] == "0 / 0 / 3 of 3"            # per pattern min / median / max
    assert row05[4] == "3/4"                       # patterns with none recovered
    assert row05[6].startswith("11/12 / 4/4")      # one negative fit, all pattern means positive


def test_icc_matches_simulated_variance_components():
    rng = np.random.default_rng(0)
    k, m, sb, sw = 400, 10, 1.0, 1.0
    g = np.repeat(np.arange(k), m)
    v = rng.normal(0, sb, k)[g] + rng.normal(0, sw, k * m)
    ic = U.icc_oneway(v, g)
    assert abs(ic["icc"] - 0.5) < 0.05
    assert abs(U.design_effect(ic["icc"], 30) - 15.5) < 1.5


@pytest.mark.skipif(not os.path.exists(os.path.join(ROOT, "results", "revision", "uncertainty", "s1_boot.jsonl.gz")),
                    reason="step 6 records not present")
def test_stored_records_complete():
    import details_io
    import uncertainty_runs as UR
    out = os.path.join(ROOT, "results", "revision", "uncertainty")
    expected = {"s1_base": 90, "s2_base": 30, "s3_base": 90, "s1_profile": 180, "s8_icc": 1200,
                "s2_boot": 250, "s3_boot": 18000, "s1_boot": 18000}
    for part, n in expected.items():
        recs, clean = details_io.load_details(os.path.join(out, f"{part}.jsonl.gz"))
        keys = {tuple(r[k] for k in UR.KEYS[part]) for r in recs}
        assert clean and len(recs) == n and len(keys) == n, part
