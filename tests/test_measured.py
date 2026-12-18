"""Helpers of the measured-data case studies (examples/measured_tools.py)."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "examples"))
import measured_tools as T  # noqa: E402
from thinfit.absorption import AbsorptionEdgeModel, tauc_urbach_alpha, classic_tauc  # noqa: E402

HAVE_DATA = os.path.exists(T.UP_XLSX)


def test_distinct_solutions_merges_duplicates_and_filters_by_delta():
    F = np.array([10.0, 10.2, 10.5, 12.0, 10.9])
    U = np.array([[0.1, 0.1], [0.1, 0.1 + 5e-4], [0.4, 0.2], [0.9, 0.9], [0.4 + 2e-3, 0.2]])
    assert T.distinct_solutions(F, U, delta=1.0, tol=1e-3) == [0, 2, 4]
    assert T.distinct_solutions(F, U, delta=0.3, tol=1e-3) == [0]


def test_flat_region_sigma_recovers_noise_sd():
    rng = np.random.default_rng(0)
    x = np.linspace(0, 10, 4000)
    y = 100 + 3 * x - 0.2 * x * x + rng.normal(0, 2.0, x.size)
    assert T.flat_region_sigma(x, y, 2, 8) == pytest.approx(2.0, rel=0.05)
    with pytest.raises(ValueError):
        T.flat_region_sigma(x, y, 2, 2.001)


def test_resampling_is_reproducible_and_keeps_residual_size():
    mu = np.full(1000, 50.0)
    a, b = T.poisson_resample(mu, 1), T.poisson_resample(mu, 1)
    assert np.array_equal(a, b) and abs(a.mean() - 50) < 1.5
    fit, res = np.zeros(10), np.arange(1.0, 11.0)
    w = T.wild_resample(fit, res, 3)
    assert np.allclose(np.abs(w), res) and np.array_equal(w, T.wild_resample(fit, res, 3))


def test_replicate_seeds_are_independent_children():
    d1, o1 = T.replicate_seeds(1, 0)
    d2, o2 = T.replicate_seeds(1, 0)
    assert np.random.default_rng(d1).random() == np.random.default_rng(d2).random()
    assert np.random.default_rng(d1).random() != np.random.default_rng(o1).random()
    assert np.random.default_rng(T.replicate_seeds(1, 1)[0]).random() != np.random.default_rng(d1).random()


def test_interval95_and_bic():
    lo, hi = T.interval95(np.r_[np.arange(1, 1001), np.nan])
    assert lo == pytest.approx(25.975) and hi == pytest.approx(975.025)
    assert np.isnan(T.interval95([np.nan])[0])
    assert T.bic_gaussian(50.0, 100, 4) == pytest.approx(100 * np.log(0.5) + 4 * np.log(100))


def test_alpha_from_absorbance():
    assert T.alpha_from_absorbance(1.0, 1000.0) == pytest.approx(np.log(10) / 1e-4)


def test_gap_does_not_depend_on_the_thickness_scale():
    """alpha = ln10 A / d: an unknown thickness only rescales y, which leaves Eg and Eu unchanged."""
    E = np.linspace(2.9, 3.7, 300)
    a = tauc_urbach_alpha(E, 3.25, 0.05, 1.0) + 0.01 * np.sin(40 * E)
    fits = []
    for scale in (1.0, 37.0):
        m = AbsorptionEdgeModel(E, scale * a)
        r = T.fit_ms(m, 3000, 5)
        fits.append(r.x[:2])
    assert np.allclose(fits[0], fits[1], atol=1e-6)
    assert classic_tauc(E, a) == pytest.approx(classic_tauc(E, 37.0 * a), abs=1e-9)


def test_edge_window_skips_fringes_and_stops_at_plateau():
    E = np.linspace(1.0, 4.5, 3500)
    A = 3.0 / (1 + np.exp(-(E - 2.6) / 0.15))           # edge turning into a plateau at about 3.2 eV
    A = A + 0.08 * np.sin(25 * E) * (E < 2.0)            # fringes in the transparent region
    A = A - 0.3 * np.exp(-((E - 3.6) / 0.1) ** 2)        # dip after the plateau
    A = A + np.where(E > 3.9, (E - 3.9) * 5, 0.0)        # rise into saturation
    lo, hi = T.edge_window(E, A)
    assert 3.0 < hi < 3.6
    assert 2.1 < lo < 2.4


def test_fit_ms_uses_the_budget_and_the_start():
    E = np.linspace(2.9, 3.7, 200)
    m = AbsorptionEdgeModel(E, tauc_urbach_alpha(E, 3.25, 0.05, 1.0))
    r = T.fit_ms(m, 1500, 0, x_start=np.array([3.25, 0.05, 1.0, 0.0]))
    assert r.evals == 1500
    assert r.x[0] == pytest.approx(3.25, abs=1e-6)


def test_multistart_solutions_shapes():
    E = np.linspace(2.9, 3.7, 100)
    m = AbsorptionEdgeModel(E, tauc_urbach_alpha(E, 3.25, 0.05, 1.0))
    F, U, X = T.multistart_solutions(m, 3, 0, max_nfev=200)
    assert F.shape == (3,) and U.shape == (3, 4) and np.allclose(X, m.lower + U * (m.upper - m.lower))


@pytest.mark.skipif(not HAVE_DATA, reason="data/measured not present")
def test_loaders():
    x, y = T.load_up_sheet("XRD Er and Yb doped", 0, 1)
    assert len(x) == 691 and np.all(np.diff(x) > 0) and np.allclose(y, np.round(y))
    x, y = T.load_inaln_xy("9mT_20W")
    assert x[0] == pytest.approx(10.0) and np.allclose(y, np.round(y))
    lam, A = T.load_inaln_uvvis("9mT_20W.xlsx")
    assert len(lam) == 4551
    assert len(T.load_inaln_parameters()) == 12


def test_report_ci_format_and_tables_have_markers():
    import measured_report as R
    assert R._ci(1.23456, 2.5) == "[1.235, 2.500]"
    assert R._ci(10, 20, "{:.0f}") == "[10, 20]"
    names = ("A_widths", "A_sizes", "A_ka2", "A_misfit", "B", "C", "D", "E")
    with open(os.path.join(ROOT, "results", "measured", "analysis", "report_tables.md"), encoding="utf-8") as fh:
        tables = fh.read()
    for name in names:
        assert f"\n## {name}\n" in tables
    report = os.path.join(ROOT, "results", "measured", "MEASURED_REPORT.md")  # working notes, not public
    if os.path.exists(report):
        with open(report, encoding="utf-8") as fh:
            text = fh.read()
        for name in names:
            assert f"<!-- BEGIN {name} -->" in text and f"<!-- END {name} -->" in text
