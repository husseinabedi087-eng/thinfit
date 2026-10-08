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
