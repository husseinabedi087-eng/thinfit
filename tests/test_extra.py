"""Tests for the additional studies: Scherrer baseline, Tauc conventions, semi-real overlap."""
import numpy as np
import pytest

from thinfit import synth, run
from thinfit.xrd import wh_fwhm_deg
from thinfit.scherrer import window_model, scherrer_size


# ---------------------------------------------------------------- Scherrer
def test_scherrer_inverts_size_only_broadening():
    # with zero strain, the WH width of size D gives back D exactly
    for two_theta, d in ((34.42, 60.0), (62.52, 30.0), (30.07, 150.0)):
        w = wh_fwhm_deg(two_theta, d, 0.0)
        assert scherrer_size(two_theta, w) == pytest.approx(d, rel=1e-9)


def test_scherrer_instrument_correction_in_quadrature():
    w_sample, w_inst = 0.20, 0.08
    w_total = np.hypot(w_sample, w_inst)
    assert scherrer_size(40.0, w_total, w_inst) == pytest.approx(scherrer_size(40.0, w_sample), rel=1e-9)
    assert np.isnan(scherrer_size(40.0, 0.05, 0.08))  # instrument wider than the peak


def test_window_model_recovers_an_isolated_peak():
    data = synth.distorted_pattern(seed=1)
    i = data["labels"].index("ZnO(101)")
    card = float(np.mean(data["windows"][i]))
    model = window_model(data["x"], data["clean"], [data["windows"][i]], card, objective_type="neyman")
    assert np.all(np.abs(model.x - card) <= 0.8 + 1e-9) and model.dim == 6
    res = run("MS-TRF", model, 3000, seed=0)
    x0, h, w, eta = model.peak_params(res.x)[0]
    # noise-free data; the only model error is the neighbouring peaks' tails in the window
    assert x0 == pytest.approx(data["true_pos"][i], abs=0.005)
    assert w == pytest.approx(data["true_fwhm_sample"][i], rel=0.05)


# ---------------------------------------------------------------- Tauc conventions (study 7)
from thinfit.absorption import tauc_fixed_range, tauc_segmented, _linear_segments  # noqa: E402


def test_fixed_range_tangent_exact_on_clean_edge():
    model, truth, _ = synth.absorption_edge(offset=0.0, noise_rel=0.0)
    eg, n = tauc_fixed_range(model.E, model.y, m=0.5)
    assert n >= 10
    assert eg == pytest.approx(truth[0], abs=1e-3)  # (alpha E)^2 is linear in the 20-70 % range


def test_fixed_range_subtracts_the_minimum():
    # a flat offset must not move T2 (the minimum is subtracted first)
    m0, truth, _ = synth.absorption_edge(offset=0.0, noise_rel=0.0)
    m1, _, _ = synth.absorption_edge(offset=0.2, noise_rel=0.0)
    assert tauc_fixed_range(m1.E, m1.y)[0] == pytest.approx(tauc_fixed_range(m0.E, m0.y)[0], abs=2e-3)


def test_linear_segments_find_a_kink():
    x = np.linspace(0, 10, 201)
    y = np.where(x < 4, 1.0, 1.0 + 3.0 * (x - 4))
    segs = _linear_segments(x, y)
    assert segs[0][0] == 0 and segs[-1][1] == len(x)
    assert all(b == c for (_, b), (c, _) in zip(segs[:-1], segs[1:]))  # contiguous cover
    assert any(abs(x[i0] - 4.0) < 0.1 for i0, _ in segs[1:])  # a breakpoint at the kink


def test_segmented_tangent_uses_baseline_on_flat_plus_line():
    # (alpha E)^2 = flat baseline b0, plus a straight Tauc line above 3.2 eV: the lines cross at 3.2
    E = np.linspace(2.5, 4.0, 301)
    tauc = 0.5 + 4.0 * np.clip(E - 3.2, 0.0, None)
    alpha = np.sqrt(tauc) / E
    eg, info = tauc_segmented(E, alpha, m=0.5)
    assert info["baseline"] and eg == pytest.approx(3.2, abs=0.01)
    # without the baseline line, the x-intercept would be 3.2 - 0.5/4 = 3.075 eV


# ---------------------------------------------------------------- semi-real overlap (study 8)
from thinfit.semireal import (rebin_sum, shift_counts, binomial_thin, fit_caglioti,  # noqa: E402
                              CagliotiPairModel)
from thinfit.profiles import caglioti_fwhm  # noqa: E402
from thinfit.xrd import XRDModel  # noqa: E402


def test_rebin_sum_keeps_total_counts():
    x = np.arange(0, 10, 0.01)
    y = np.arange(len(x), dtype=float)
    xb, yb = rebin_sum(x, y, 2)
    assert len(xb) == len(x) // 2 and yb.sum() == y.sum()
    assert xb[0] == pytest.approx(0.005)


def test_shift_counts_moves_by_whole_steps():
    x = np.round(np.arange(0, 1, 0.01), 2)
    y = np.arange(len(x), dtype=float)
    xs, ys = shift_counts(x, y, 3)   # content moves 0.03 deg to higher angle
    assert xs[0] == pytest.approx(0.03) and ys[0] == y[0] and len(xs) == len(ys)
    xs, ys = shift_counts(x, y, -3)
    assert xs[0] == pytest.approx(0.0) and ys[0] == y[3]


def test_binomial_thinning_scales_the_poisson_mean():
    rng = np.random.default_rng(0)
    counts = rng.poisson(200.0, 200000)
    thinned = binomial_thin(counts, 0.3, np.random.default_rng(1))
    assert thinned.mean() == pytest.approx(60.0, rel=0.01)
    assert thinned.var() == pytest.approx(60.0, rel=0.03)  # still Poisson: variance = mean


def test_fit_caglioti_recovers_known_parameters():
    uvw = (0.01, -0.005, 0.004)
    tt = np.array([25.0, 31.0, 43.0, 51.0, 57.0, 68.0, 79.0])
    u, v, w = fit_caglioti(tt, caglioti_fwhm(tt, *uvw))
    assert (u, v, w) == pytest.approx(uvw, abs=1e-8)


def test_caglioti_pair_model_reproduces_free_model():
    data = synth.overlap_pair(seed=0)[0]
    uvw = [(0.0, 0.0, 0.18 ** 2), (0.0, 0.0, 0.22 ** 2)]  # constant widths 0.18 and 0.22 deg
    cm = CagliotiPairModel(data.x, data.y, data.windows, bg_order=2, caglioti=uvw)
    fm = XRDModel(data.x, data.y, data.windows, width_model="free", bg_order=2)
    assert cm.dim == 3 * 2 + 3 and len(cm.lower) == cm.dim == len(cm.upper)
    p_c = np.array([62.6, 300.0, 0.4, 62.8, 900.0, 0.6, 60.0, -5.0, 2.0])
    p_f = np.array([62.6, 300.0, 0.18, 0.4, 62.8, 900.0, 0.22, 0.6, 60.0, -5.0, 2.0])
    assert np.allclose(cm.simulate(p_c), fm.simulate(p_f))
    assert cm.peak_params(p_c)[:, 2] == pytest.approx([0.18, 0.22])
