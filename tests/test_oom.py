"""Unit tests of the out-of-model generators (thinfit/oom.py) and the step 7 runner helpers."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "examples"))
from thinfit import oom  # noqa: E402
from thinfit.profiles import ka2_position, CU_KA1  # noqa: E402
from thinfit.xrd import wh_fwhm_deg  # noqa: E402

U = oom.fine_grid(half=4.0, step=0.0005)
TRAPZ = getattr(np, "trapezoid", None) or np.trapz


# ------------------------------------------------------------------ sample profiles
@pytest.mark.parametrize("fl,fg", [(0.1, 0.0), (0.0, 0.1), (0.08, 0.15), (0.3, 0.05)])
def test_voigt_normalized_and_fwhm(fl, fg):
    f = oom.voigt(U, fl, fg) if fg > 0 else oom.voigt(U, fl, 0.0)
    if fl == 0:
        f = oom.voigt(U, 1e-12, fg)
    w, ib = oom.measure_width(U, f)
    tail = (2 / np.pi) * np.arctan(fl / 2 / U.max()) if fl else 0.0      # Lorentzian area beyond the grid
    assert TRAPZ(f, U) == pytest.approx(1.0 - tail * 1.0, abs=2e-3)
    # Olivero-Longbothum is accurate to 0.02 %
    assert w == pytest.approx(oom.voigt_fwhm_from_components(fl, fg), rel=1e-3)


def test_voigt_limits_lorentz_and_gauss():
    w = 0.2
    lor = oom.voigt(U, w, 0.0)
    assert np.allclose(lor, (w / (2 * np.pi)) / (U ** 2 + (w / 2) ** 2), rtol=1e-6)
    gau = oom.voigt(U, 1e-12, w)
    s = w / (2 * np.sqrt(2 * np.log(2)))
    assert np.allclose(gau, np.exp(-0.5 * (U / s) ** 2) / (s * np.sqrt(2 * np.pi)), atol=1e-6)
    # integral breadths: Lorentz pi/2 * FWHM, Gauss sqrt(pi / (4 ln 2)) * FWHM
    assert oom.measure_width(U, gau)[1] == pytest.approx(np.sqrt(np.pi / (4 * np.log(2))) * w, rel=1e-4)
    big = oom.fine_grid(half=200.0, step=0.002)
    assert oom.measure_width(big, oom.voigt(big, w, 0.0))[1] == pytest.approx(np.pi / 2 * w, rel=2e-3)


@pytest.mark.parametrize("m", [1.5, 2.0, 3.0, 10.0])
def test_pearson7_normalized_fwhm(m):
    f = oom.pearson7(U, 0.2, m)
    assert oom.measure_width(U, f)[0] == pytest.approx(0.2, rel=1e-4)
    assert TRAPZ(f, U) == pytest.approx(1.0, abs=2e-3 if m < 2 else 1e-4)   # tails beyond +-4 deg


def test_pearson7_limits():
    w = 0.2
    lor = oom.pearson7(U, w, 1.0)
    assert np.allclose(lor, (w / (2 * np.pi)) / (U ** 2 + (w / 2) ** 2), rtol=1e-9)
    gau = oom.pearson7(U, w, 2000.0)
    s = w / (2 * np.sqrt(2 * np.log(2)))
    assert np.allclose(gau, np.exp(-0.5 * (U / s) ** 2) / (s * np.sqrt(2 * np.pi)), atol=2e-3 * gau.max())


def test_voigt_components_for_target_fwhm_and_eta():
    fl, fg = oom.voigt_components_for(0.2, 0.5)
    assert oom.measure_width(U, oom.voigt(U, fl, fg))[0] == pytest.approx(0.2, rel=1e-6)
    q = fl / 0.2
    assert 1.36603 * q - 0.47719 * q * q + 0.11116 * q ** 3 == pytest.approx(0.5, abs=1e-9)


def test_wh_components_sum_to_wh_fwhm():
    tt, d, e = 62.5, 30.0, 2e-3
    fl, fg = oom.wh_components_deg(tt, d, e)
    assert fl + fg == pytest.approx(float(wh_fwhm_deg(tt, d, e)), rel=1e-12)
    # the Voigt of these components is narrower than the linear sum the fitted WH model assumes
    assert oom.voigt_fwhm_from_components(fl, fg) < fl + fg


def test_measure_width_triangle():
    f = np.clip(1 - np.abs(U) / 0.1, 0, None)    # FWHM 0.1, area 0.1, max 1
    w, ib = oom.measure_width(U, f)
    assert w == pytest.approx(0.1, rel=1e-6) and ib == pytest.approx(0.1, rel=1e-5)


# ------------------------------------------------------------------ instrument
def test_emission_lines_positions_widths_ratio():
    ins = oom.Instrument()
    u = oom.fine_grid(half=4.0, step=0.0002)
    tt = 62.5
    e = ins.emission(u, tt)
    du = u[1] - u[0]
    assert e.sum() * du == pytest.approx(1.0, abs=2e-3)       # Lorentz tails beyond +-4 deg
    # Ka1 maximum at the Ka1 position of the fitted model, Ka2 maximum at ka2_position
    i1 = np.argmax(np.where(u < 0.08, e, 0))
    assert abs(u[i1]) < 0.002
    i2 = np.argmax(np.where(u > 0.1, e, 0))
    assert u[i2] == pytest.approx(ka2_position(tt) - tt, abs=0.003)
    # Ka2/Ka1 area ratio of the table: (1.53 + 0.754) / (3.91 + 0.474) = 0.521
    ka1 = oom.Instrument(lines=oom.CU_KA_LINES[:2]).emission(u, tt) * 4.384
    ka2 = oom.Instrument(lines=oom.CU_KA_LINES[2:]).emission(u, tt) * 2.284
    assert np.allclose((ka1 + ka2) / (4.384 + 2.284), e, atol=1e-12)
    assert ka2.sum() / ka1.sum() == pytest.approx(2.284 / 4.384, rel=2e-3)
    # Ka11 FWHM 2.275 eV -> 2 tan(theta) dE / E in 2-theta
    th = np.deg2rad(tt / 2)
    assert np.rad2deg(2 * np.tan(th) * 2.275 / 8047.8254) == pytest.approx(0.0197, abs=2e-4)


def test_slit_box_and_kernel_normalized():
    ins = oom.Instrument(slit_mm=0.3, radius=240.0)
    assert ins.slit_deg == pytest.approx(np.rad2deg(0.3 / 240), rel=1e-12)
    u = oom.fine_grid()
    for tt in (21.4, 45.0, 75.0):
        k = ins.kernel(u, tt)
        assert k.sum() * (u[1] - u[0]) == pytest.approx(1.0, abs=1e-9)
        assert np.all(k >= -1e-12)


def test_fcj_support_normalization_and_asymmetry():
    ins = oom.Instrument()
    u = oom.fine_grid(half=2.0, step=0.0005)
    du = u[1] - u[0]
    for tt in (25.0, 45.0, 80.0):
        f = ins.fcj(u, tt)
        assert f.sum() * du == pytest.approx(1.0, abs=1e-12)
        L, H, S = ins.radius, ins.h_half, ins.s_half
        phi_min = np.rad2deg(np.arccos(np.cos(np.deg2rad(tt)) * np.sqrt(((H + S) / L) ** 2 + 1)))
        nz = u[f > 0]
        assert nz.max() <= du and nz.min() >= phi_min - tt - du      # only on the low-angle side
        assert np.sum(u * f) * du < 0                                 # centroid shifted to low angle
    # the asymmetry shrinks towards 90 deg
    m25 = np.sum(u * ins.fcj(u, 25.0)) * du
    m80 = np.sum(u * ins.fcj(u, 80.0)) * du
    assert abs(m80) < abs(m25)
    with pytest.raises(ValueError):
        ins.fcj(u, 95.0)


def test_fcj_vanishes_without_axial_divergence():
    ins = oom.Instrument(s_half=1e-4, h_half=2e-4)
    u = oom.fine_grid(half=1.0, step=0.0005)
    f = ins.fcj(u, 40.0)
    assert np.sum(np.abs(u) * f) * (u[1] - u[0]) < 1e-4            # collapses to a delta at 0


def test_peak_on_grid_without_instrument_adds_ka2_like_the_model():
    u = oom.fine_grid(half=3.0, step=0.001)
    s = oom.pearson7(u, 0.2, 2.0)
    f = oom.peak_on_grid(u, 62.5, s)
    du = u[1] - u[0]
    assert f.sum() * du == pytest.approx(1.0, abs=1e-12)
    shift = ka2_position(62.5) - 62.5
    # at the Ka2 centre: 0.5 x Ka1 peak plus the Ka1 tail
    tail = np.interp(shift, u, s)
    assert np.interp(shift, u, f) / np.interp(0.0, u, f) == pytest.approx((0.5 * s.max() + tail) / (s.max() + 0.5 * np.interp(-shift, u, s)), rel=1e-3)


def test_render_peaks_height_and_position():
    x = np.arange(60.0, 65.0, 0.005)
    u = oom.fine_grid(half=3.0)
    s = oom.voigt(u, 0.08, 0.15)
    y = oom.render_peaks(x, [62.5], [1000.0], [s], u, oom.Instrument())
    assert y.max() == pytest.approx(1000.0, rel=2e-3)
    assert abs(x[np.argmax(y)] - 62.5) < 0.02


# ------------------------------------------------------------------ backgrounds and data sets
def test_gp_draw_smooth_and_scaled():
    rng = np.random.default_rng(0)
    x = np.arange(24, 75, 0.02)
    draws = np.array([oom.gp_draw(x, rng, 10.0, 3.0) for _ in range(40)])
    assert np.std(draws) == pytest.approx(10.0, rel=0.25)
    # correlated: neighbouring points nearly equal, points 10 lengths apart nearly independent
    d = draws[:, 1:] - draws[:, :-1]
    assert np.max(np.abs(d)) < 0.5
    c = np.corrcoef(draws[:, 100], draws[:, 100 + 1500])[0, 1]
    assert abs(c) < 0.5


def test_realistic_background_positive_with_halo():
    rng = np.random.default_rng(1)
    x = np.arange(18, 75, 0.02)
    bg = oom.realistic_background(x, rng, level=60, halo=(150, 22, 8), gp_sd=1e-6)
    assert bg.min() >= 5
    assert bg[np.argmin(np.abs(x - 22))] == pytest.approx(210, abs=0.01)


@pytest.mark.parametrize("scen", list(oom.SCENARIOS))
def test_oom_pattern_truth_and_shape(scen):
    d = oom.oom_pattern(scen, np.random.default_rng(3), instrument=oom.Instrument())
    assert len(d["x"]) == 2551 and np.all(d["y"] >= 0)
    shape = oom.SCENARIOS[scen][0]
    if shape == "voigt":
        fl, fg = oom.wh_components_deg(d["true_pos"], np.array([60, 30])[d["phases"]], np.array([1e-3, 2e-3])[d["phases"]])
        assert np.allclose(d["true_fwhm_sample"], oom.voigt_fwhm_from_components(fl, fg), rtol=2e-3)
        assert np.all(d["true_fwhm_sample"] < d["true_fwhm_wh"])
    else:  # Pearson VII and pseudo-Voigt keep the WH FWHM exactly
        assert np.allclose(d["true_fwhm_sample"], d["true_fwhm_wh"], rtol=2e-3)
    assert np.all((d["m7"] >= 1.5) & (d["m7"] <= 3.0))


@pytest.mark.parametrize("scen", list(oom.SCENARIOS))
def test_oom_pair_widths(scen):
    d = oom.oom_pair(scen, 1.0, np.random.default_rng(4), instrument=oom.Instrument())
    assert np.allclose(d["true_fwhm_sample"], 0.2, rtol=1e-3)
    assert d["true_pos"][0] < d["true_pos"][1] and len(d["x"]) == 201


def test_lab6_positions():
    pos = oom.lab6_positions()
    # LaB6 (100) and (110) with a = 4.156826 A and Cu Ka1
    assert pos[0] == pytest.approx(21.358, abs=0.01)
    assert pos[1] == pytest.approx(30.384, abs=0.01)
    assert pos.max() < 90


# ------------------------------------------------------------------ thin-film optics
def test_film_lossless_energy_conservation():
    lam = np.linspace(300, 800, 101)
    T, R = oom.film_on_glass(lam, 2.0 + 0j, 500.0)
    assert np.allclose(T + R, 1.0, atol=1e-12)


def test_film_quarter_and_half_wave():
    lam, n1, ns = 550.0, 2.0, 1.52
    rf, tf, _ = oom.film_rt(lam, n1 + 0j, lam / (4 * n1), ns)
    assert rf == pytest.approx(((ns - n1 ** 2) / (ns + n1 ** 2)) ** 2, rel=1e-12)
    rf, tf, _ = oom.film_rt(lam, n1 + 0j, lam / (2 * n1), ns)
    assert rf == pytest.approx(((1 - ns) / (1 + ns)) ** 2, rel=1e-12)
    assert rf + tf == pytest.approx(1.0, abs=1e-12)


def test_film_zero_thickness_is_bare_substrate():
    ns = 1.52
    T, R = oom.film_on_glass(np.array([400.0]), 2.1 + 0.3j, 0.0, ns)
    r = ((ns - 1) / (ns + 1)) ** 2
    assert T[0] == pytest.approx((1 - r) ** 2 / (1 - r * r), rel=1e-12)
    assert R[0] == pytest.approx(r + (1 - r) ** 2 * r / (1 - r * r), rel=1e-12)


def test_film_beer_lambert_when_index_matched():
    lam = np.linspace(300, 500, 21)
    alpha = 1e4                                         # cm^-1 (k ~ 0.03)
    k = alpha * lam * 1e-7 / (4 * np.pi)
    rf, tf, _ = oom.film_rt(lam, 1.0 + 1j * k, 1000.0, n_sub=1.0)
    assert np.allclose(tf, np.exp(-alpha * 1000e-7), rtol=2e-3)  # k << n: interface reflection ~ k^2 / 4
    k = 1e3 * lam * 1e-7 / (4 * np.pi)                                # 10x smaller k: 100x closer
    _, tf, _ = oom.film_rt(lam, 1.0 + 1j * k, 1000.0, n_sub=1.0)
    assert np.allclose(tf, np.exp(-1e3 * 1000e-7), rtol=2e-5)
    assert np.all(rf < 1e-3)                                          # |r|^2 ~ (k/2)^2 with interference


def test_film_reciprocity_of_absorbing_film():
    lam = np.linspace(320, 480, 9)
    N = 2.1 + 0.2j
    rf, tf, rb = oom.film_rt(lam, N, 300.0, n_sub=1.52)
    rr, tr, _ = oom.film_rt(lam, N, 300.0, n_sub=1.0, n0=1.52)    # the same stack seen from the glass
    assert np.allclose(tr, tf, rtol=1e-12)                          # T is reciprocal
    assert np.allclose(rr, rb, rtol=1e-12)                          # back reflectance used for the substrate
    assert np.all(np.abs(rf - rb) > 1e-4)                           # R is not, when the film absorbs


def test_optical_spectrum_and_practitioner_curves():
    spec = oom.optical_spectrum(200.0, np.random.default_rng(0), noise_t=0.0, noise_r=0.0)
    assert len(spec["lam"]) == 201 and np.all((spec["T"] > 0) & (spec["T"] < 1)) and np.all(spec["R"] > 0)
    assert np.all(spec["T"] + spec["R"] < 1 + 1e-12)
    cur = oom.practitioner_curves(spec)
    assert np.all(np.diff(cur["E"]) > 0)
    # (b) approaches the true alpha where absorption is strong (interference damped)
    a_true = np.interp(cur["E"], spec["E"][::-1], spec["alpha"][::-1])
    strong = a_true > 8e4
    assert np.allclose(cur["alpha"][strong], a_true[strong], rtol=0.1)
    # thicker films are truncated (T below 0.5 %)
    thick = oom.practitioner_curves(oom.optical_spectrum(1000.0, np.random.default_rng(0)))
    assert thick["n_kept"] < cur["n_kept"]


def test_cauchy_values():
    assert oom.cauchy_n(500.0) == pytest.approx(2.0548, abs=1e-3)
    assert oom.cauchy_n(380.0) == pytest.approx(2.2236, abs=1e-3)


# ------------------------------------------------------------------ runner helpers
def test_runner_task_lists_and_seeds():
    import argparse
    import oom_runs as R
    a = argparse.Namespace(seeds=2, scale=1.0, thr_n=200)
    lab6 = [dict(seed=0, uvw=[0.01, -0.01, 0.007]), dict(seed=1, uvw=[0.01, -0.01, 0.007])]
    recs = dict(lab6=lab6)
    assert len(R.build_tasks("pair", a, recs)) == 2 * 7 * 3
    assert len(R.build_tasks("pattern", a, recs)) == 2 * 8 * 2
    assert len(R.build_tasks("optics", a, recs)) == 2 * 3
    assert len(R.build_tasks("pair_thr", a, recs)) == 3 * 2
    # the same dataset for every fit type and method of a seed; different datasets across seeds
    r0 = R._rng(R.CODE["pattern_data"], 0, 5).random(3)
    assert np.allclose(r0, R._rng(R.CODE["pattern_data"], 0, 5).random(3))
    assert not np.allclose(r0, R._rng(R.CODE["pattern_data"], 0, 6).random(3))


# ------------------------------------------------------------------ analysis: WH conventions on exact widths
def _phase_widths(shape, d=30.0, e=2e-3, m7=2.0):
    from thinfit.synth import PBS_PEAKS
    pos = np.array([p for _, p, _ in PBS_PEAKS])
    u = oom.fine_grid(half=6.0, step=0.0005)
    fw, ib = [], []
    for p in pos:
        if shape == "voigt":
            fl, fg = oom.wh_components_deg(p, d, e)
            f = oom.voigt(u, fl, fg)
        else:
            f = oom.pearson7(u, float(wh_fwhm_deg(p, d, e)), m7)
        w, b = oom.measure_width(u, f)
        fw.append(w)
        ib.append(b)
    return pos, np.array(fw), np.array(ib)


def test_linear_wh_exact_on_linear_widths():
    import analyze_oom as A
    pos, fw, ib = _phase_widths("pearson7")
    conv = A.wh_conventions(pos, fw, ib)
    D, e = conv["linear FWHM"]
    assert D == pytest.approx(30.0, rel=1e-3) and e == pytest.approx(2e-3, rel=1e-3)


def test_wh_conventions_on_voigt():
    """Linear FWHM-WH is biased for Voigt profiles (size high, strain low); Halder-Wagner on FWHM is
    within a few per cent (the Voigt FWHM is close to the parabolic Lorentz-Gauss rule)."""
    import analyze_oom as A
    pos, fw, ib = _phase_widths("voigt")
    conv = A.wh_conventions(pos, fw, ib)
    D, e = conv["linear FWHM"]
    assert D > 30.0 * 1.05 and e < 2e-3 * 0.95
    D, e = conv["Halder-Wagner FWHM"]
    assert D == pytest.approx(30.0, rel=0.03) and e == pytest.approx(2e-3, rel=0.05)


def test_wh_conventions_quadratic_exact_for_gaussian_sum():
    import analyze_oom as A
    from thinfit.synth import PBS_PEAKS
    pos = np.array([p for _, p, _ in PBS_PEAKS])
    th = np.deg2rad(pos) / 2
    lam = CU_KA1 / 10
    w = np.rad2deg(np.sqrt((0.9 * lam / 30.0) ** 2 + (4 * 2e-3 * np.sin(th)) ** 2) / np.cos(th))
    D, e = A.wh_conventions(pos, w, w)["quadratic FWHM"]
    assert D == pytest.approx(30.0, rel=1e-9) and e == pytest.approx(2e-3, rel=1e-9)
