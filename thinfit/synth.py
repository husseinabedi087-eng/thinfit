"""Synthetic benchmark data with known ground truth.

Reference peak positions follow the cards used in the PbS/ZnO protocol
(PbS JCPDS 05-0592, ZnO JCPDS 36-1451, Cu Ka1). Relative intensities are
approximate card values and only serve to make realistic test patterns.
Every generator returns (model, truth_vector, clean_curve).
"""
import numpy as np

from .xrd import XRDModel, wh_fwhm_deg
from .absorption import AbsorptionEdgeModel, tauc_urbach_alpha, wavelength_to_energy
from .profiles import chebyshev_background, pseudo_voigt, ka2_position, KA2_RATIO

# (label, 2-theta Ka1 in deg, approximate relative intensity)
PBS_PEAKS = [("PbS(111)", 25.96, 84), ("PbS(200)", 30.07, 100), ("PbS(220)", 43.06, 57),
             ("PbS(311)", 50.97, 35), ("PbS(222)", 53.40, 16), ("PbS(400)", 62.52, 10)]
ZNO_PEAKS = [("ZnO(100)", 31.77, 57), ("ZnO(002)", 34.42, 44), ("ZnO(101)", 36.25, 100),
             ("ZnO(102)", 47.54, 23), ("ZnO(110)", 56.60, 32), ("ZnO(103)", 62.86, 29),
             ("ZnO(112)", 67.96, 23), ("ZnO(004)", 72.56, 2)]


def _render(x, peaks, bg, x_min, x_max, with_ka2=True):
    y = chebyshev_background(x, bg, x_min, x_max)
    for x0, h, w, eta in peaks:
        y = y + pseudo_voigt(x, x0, h, w, eta)
        if with_ka2:
            y = y + pseudo_voigt(x, ka2_position(x0), KA2_RATIO * h, w, eta)
    return y


def overlap_pair(separation_fwhm=1.0, fwhm=(0.20, 0.20), height=(400.0, 1200.0),
                 eta=(0.5, 0.5), width_model="free", bg_level=60.0, window_tol=0.30,
                 position_jitter=0.08, step=0.02, center=62.69, half_range=2.0, seed=0):
    """Two overlapping peaks from two phases: PbS(400) on the shoulder of ZnO(103).

    separation_fwhm: peak distance in units of the mean FWHM (smaller = harder).
    Windows are the nominal positions +- window_tol, as an analyst sets them from
    reference cards; true positions are jittered inside (strain, zero shift).
    width_model: "free" or "shared_eta" (with one peak per phase, "wh" is not identifiable).
    """
    rng = np.random.default_rng(seed)
    x = np.arange(center - half_range, center + half_range + step / 2, step)
    sep = separation_fwhm * float(np.mean(fwhm))
    nominal = np.array([center - sep / 2, center + sep / 2])
    true_pos = np.sort(nominal + rng.uniform(-position_jitter, position_jitter, 2))
    peaks = np.array([[true_pos[i], height[i], fwhm[i], eta[i]] for i in range(2)])
    bg = np.array([bg_level, -0.1 * bg_level, 0.05 * bg_level])
    clean = _render(x, peaks, bg, x.min(), x.max())
    y = rng.poisson(np.clip(clean, 0, None)).astype(float)
    windows = [(n - window_tol, n + window_tol) for n in nominal]
    model = XRDModel(x, y, windows, phases=[0, 1], width_model=width_model, bg_order=2,
                     labels=["PbS(400)", "ZnO(103)"])
    truth = model.pack(peaks, bg, phase_eta=list(eta))
    return model, truth, clean


def full_pattern(size_nm=(60.0, 30.0), strain=(1.0e-3, 2.0e-3), eta=(0.4, 0.6),
                 width_model="free", scale=3000.0, texture_002=8.0, pbs_fraction=0.5,
                 bg_level=80.0, window_tol=0.30, position_jitter=0.08, step=0.02,
                 two_theta=(24.0, 75.0), seed=0):
    """Whole ZnO-nanorod + PbS pattern, 14 peaks; phase 0 = ZnO, phase 1 = PbS.

    True widths follow Williamson-Hall with the given size (nm) and strain per phase,
    so every width model can be scored against the same ground truth.
    Dimension: 59 ("free"), 47 ("shared_eta"), 37 ("wh").
    """
    rng = np.random.default_rng(seed)
    x = np.arange(two_theta[0], two_theta[1] + step / 2, step)
    rows, labels, phases = [], [], []
    for ph, table in ((0, ZNO_PEAKS), (1, PBS_PEAKS)):
        for lab, pos, rel in table:
            boost = texture_002 if lab in ("ZnO(002)", "ZnO(004)") else 1.0
            amp = rel * boost if ph == 0 else rel * pbs_fraction * 4.0
            rows.append([pos, amp])
            labels.append(lab)
            phases.append(ph)
    rows = np.array(rows, float)
    phases = np.array(phases)
    rows[:, 1] *= scale / rows[:, 1].max()
    nominal = rows[:, 0].copy()
    pos = nominal + rng.uniform(-position_jitter, position_jitter, len(rows))
    fwhm = wh_fwhm_deg(pos, np.asarray(size_nm)[phases], np.asarray(strain)[phases])
    peaks = np.column_stack([pos, rows[:, 1], fwhm, np.asarray(eta)[phases]])
    bg = np.array([bg_level, -0.3 * bg_level, 0.1 * bg_level])
    clean = _render(x, peaks, bg, x.min(), x.max())
    y = rng.poisson(np.clip(clean, 0, None)).astype(float)
    windows = [(n - window_tol, n + window_tol) for n in nominal]
    model = XRDModel(x, y, windows, phases=phases, width_model=width_model, bg_order=2,
                     labels=labels)
    truth = model.pack(peaks, bg, phase_eta=list(eta), phase_d=list(size_nm),
                       phase_eps=list(strain))
    return model, truth, clean


def absorption_edge(eg=3.27, eu=0.08, m=0.5, alpha_top=1.0, offset=0.05,
                    noise_rel=0.01, wavelength_nm=(300.0, 500.0), step_nm=1.0, seed=0):
    """Absorption spectrum with known Eg and Urbach energy (defaults: ZnO-like)."""
    rng = np.random.default_rng(seed)
    lam = np.arange(wavelength_nm[0], wavelength_nm[1] + step_nm / 2, step_nm)
    E = wavelength_to_energy(lam)
    e_max = E.max()
    c = alpha_top * e_max / (e_max - eg) ** m  # alpha(E_max) ~ alpha_top
    clean = tauc_urbach_alpha(E, eg, eu, c, m) + offset
    sigma = noise_rel * alpha_top
    y = clean + rng.normal(0.0, sigma, E.size)
    model = AbsorptionEdgeModel(E, y, m=m, sigma=sigma)  # sorts by energy
    truth = np.array([eg, eu, c, offset])
    return model, truth, clean[np.argsort(E)]
