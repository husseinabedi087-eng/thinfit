import numpy as np
import pytest

from thinfit.profiles import pseudo_voigt, ka2_position
from thinfit.absorption import tauc_urbach_alpha, junction_offset, classic_tauc
from thinfit import synth, run
from thinfit.metrics import scherrer_size_nm


@pytest.mark.parametrize("eta", [0.0, 0.3, 1.0])
def test_pseudo_voigt_fwhm(eta):
    x = np.linspace(-2, 2, 400001)
    y = pseudo_voigt(x, 0.0, 1.0, 0.4, eta)
    above = x[y >= 0.5]
    assert above.max() - above.min() == pytest.approx(0.4, abs=1e-4)


def test_ka2_shift_grows_with_angle():
    # Cu Ka1/Ka2 splitting: ~0.07 deg near 30 deg, ~0.18 deg near 70 deg
    assert ka2_position(30.0) - 30.0 == pytest.approx(0.077, abs=0.01)
    assert ka2_position(70.0) - 70.0 == pytest.approx(0.19, abs=0.02)


@pytest.mark.parametrize("m", [0.5, 2.0])
def test_tauc_urbach_continuity(m):
    eg, eu, c = 3.27, 0.08, 1.0
    et = eg + junction_offset(eg, eu, m)
    h = 1e-7
    lo, mid, hi = tauc_urbach_alpha(np.array([et - h, et, et + h]), eg, eu, c, m)
    assert lo == pytest.approx(mid, rel=1e-5) and hi == pytest.approx(mid, rel=1e-5)
    # log-derivative continuity: slope of ln(alpha) equals 1/Eu on both sides
    d_above = (np.log(tauc_urbach_alpha(et + 2e-5, eg, eu, c, m)) - np.log(hi)) / (2e-5 - h)
    assert d_above == pytest.approx(1.0 / eu, rel=1e-2)


@pytest.mark.parametrize("maker,kw", [
    (synth.overlap_pair, {"width_model": "free"}),
    (synth.overlap_pair, {"width_model": "shared_eta"}),
    (synth.full_pattern, {"width_model": "free"}),
    (synth.full_pattern, {"width_model": "shared_eta"}),
    (synth.full_pattern, {"width_model": "wh"}),
    (synth.absorption_edge, {}),
])
def test_truth_is_inside_bounds(maker, kw):
    model, truth, _ = maker(seed=3, **kw)
    assert truth.size == model.dim
    assert np.all(truth >= model.lower) and np.all(truth <= model.upper)


def test_width_models_render_the_same_truth():
    curves = []
    for wm in ("free", "shared_eta", "wh"):
        model, truth, clean = synth.full_pattern(width_model=wm, seed=5)
        curves.append(model.simulate(truth))
        assert np.allclose(model.simulate(truth), clean)
    assert np.allclose(curves[0], curves[2])
    dims = [synth.full_pattern(width_model=wm)[0].dim for wm in ("free", "shared_eta", "wh")]
    assert dims == [59, 47, 37]


def test_objective_minimum_near_truth():
    model, truth, _ = synth.overlap_pair(seed=1)
    # Poisson noise: reduced chi-square at the truth should be close to 1
    assert model.reduced_chi2(truth) == pytest.approx(1.0, abs=0.2)


def test_classic_tauc_on_clean_edge():
    model, truth, clean = synth.absorption_edge(offset=0.0, noise_rel=0.0)
    eg = classic_tauc(model.E, model.y, m=0.5)  # model.y is sorted with model.E
    assert eg == pytest.approx(truth[0], abs=0.05)


def test_budget_is_respected():
    model, _, _ = synth.overlap_pair(seed=0)
    for method in ("MS-TRF", "DE", "PSO", "GWO", "CMA-ES", "DE+TRF"):
        res = run(method, model, max_evals=600, seed=0)
        assert res.evals <= 600, method


def test_scherrer_order_of_magnitude():
    # 0.2 deg FWHM at 34.4 deg -> about 42 nm
    assert scherrer_size_nm(34.42, 0.20) == pytest.approx(41.6, abs=1.0)


@pytest.mark.parametrize("kw,remedy", [
    ({}, {}),
    ({"instrument": synth.LAB_INSTRUMENT}, {"instrument": synth.LAB_INSTRUMENT}),
    ({"d_c_axis": 150.0}, {"split_00l": True}),
    ({"d_c_axis": 150.0, "instrument": synth.LAB_INSTRUMENT},
     {"split_00l": True, "instrument": synth.LAB_INSTRUMENT, "bg_order": 6}),
])
def test_remedied_model_reproduces_distorted_data(kw, remedy):
    data = synth.distorted_pattern(seed=2, **kw)
    model = synth.pattern_model(data, **remedy)
    truth = synth.pattern_truth(data, model)
    assert np.all(truth >= model.lower) and np.all(truth <= model.upper)
    assert np.allclose(model.simulate(truth), data["clean"])


def test_edge_extended_model_reproduces_exciton_and_scatter():
    model, truth, clean = synth.absorption_edge(exciton=(0.25, -0.03, 0.04), scatter=0.1,
                                                fit_exciton=True, fit_scatter=True, seed=0)
    p = np.concatenate([truth, [0.25, truth[0] - 0.03, 0.04, 0.1]])
    assert np.allclose(model.simulate(p), clean)


# ---------------------------------------------------------------- Poisson deviance objective
def _manual_deviance(m, y):
    m = np.maximum(m, 1e-6)
    ylog = np.where(y > 0, y * np.log(np.where(y > 0, y, 1.0) / m), 0.0)
    return 2.0 * (m - y + ylog)


def test_default_objective_is_neyman_and_unchanged():
    model, truth, _ = synth.full_pattern(width_model="wh", seed=1)
    assert model.objective_type == "neyman"
    r = (model.simulate(truth) - model.y) / np.sqrt(np.maximum(model.y, 1.0))
    assert model.objective(truth) == pytest.approx(float(r @ r), rel=1e-12)


def test_deviance_matches_formula_including_zero_counts():
    model, truth, _ = synth.overlap_pair(seed=4, objective_type="deviance")
    model.y[::7] = 0.0  # force y = 0 bins, where y ln(y/m) must be 0
    m = model.simulate(truth)
    d = _manual_deviance(m, model.y)
    r = model.residuals(truth)
    assert np.all(np.isfinite(r))
    assert model.objective(truth) == pytest.approx(d.sum(), rel=1e-12)
    assert np.allclose(r ** 2, d)
    assert np.all(np.sign(r[r != 0]) == np.sign((m - model.y)[r != 0]))


def test_deviance_is_zero_when_model_equals_data():
    model, truth, clean = synth.full_pattern(width_model="wh", seed=2, objective_type="deviance")
    model.y = clean.copy()
    assert model.objective(truth) == pytest.approx(0.0, abs=1e-8)


def test_deviance_finite_for_negative_model():
    model, truth, _ = synth.overlap_pair(seed=0, objective_type="deviance")
    p = truth.copy()
    p[-model.n_bg] = -500.0  # background far below zero
    assert np.isfinite(model.objective(p)) and model.objective(p) > model.objective(truth)


def test_deviance_calibrated_at_truth():
    # At the true parameters nothing is fitted, so compare per data point (not per dof).
    # One 2551-point pattern scatters by ~0.03, so average 20 datasets (sd of mean ~0.007).
    dev, ney = [], []
    for seed in range(20):
        model, truth, _ = synth.full_pattern(width_model="wh", seed=seed, objective_type="deviance")
        dev.append(model.objective(truth) / len(model.y))
        model.objective_type = "neyman"
        ney.append(model.objective(truth) / len(model.y))
    assert np.mean(dev) == pytest.approx(1.0, abs=0.02)
    assert np.mean(ney) - np.mean(dev) > 0.01  # Neyman's low-count bias, paired by dataset


def test_unknown_objective_rejected():
    with pytest.raises(ValueError):
        synth.overlap_pair(objective_type="pearson")
