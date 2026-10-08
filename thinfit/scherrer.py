"""Single-reflection analysis as done in many thin-film papers: one window, one peak, Scherrer.

A window of +-half_window deg around a reference-card position is cut from the pattern and
fitted with pseudo-Voigt peak(s) (each with its Ka2 twin) on a linear background. The
crystallite size then follows from the Scherrer equation, D = K lambda / (beta cos theta),
with beta the fitted FWHM in radians, optionally corrected for the instrument by
beta_corr = sqrt(beta^2 - beta_inst^2). Scherrer ignores microstrain by construction.
"""
import numpy as np

from .xrd import XRDModel
from .metrics import scherrer_size_nm


def window_model(x, y, windows, center, half_window=0.8, bg_order=1, objective_type="deviance",
                 labels=None):
    """XRDModel ("free" widths) on the data within +-half_window deg of `center`.

    windows: allowed 2-theta range of each peak in the window (first = the reflection analysed).
    """
    x, y = np.asarray(x, float), np.asarray(y, float)
    sel = np.abs(x - center) <= half_window + 1e-9
    return XRDModel(x[sel], y[sel], list(windows), width_model="free", bg_order=bg_order,
                    objective_type=objective_type, labels=labels)


def scherrer_size(two_theta_deg, fwhm_deg, inst_fwhm_deg=0.0, k=0.9):
    """Scherrer size (nm), optionally with the instrument width removed in quadrature.

    Returns nan when the instrument width is not smaller than the measured width.
    """
    fwhm, inst = float(fwhm_deg), float(inst_fwhm_deg)
    if inst > 0:
        b2 = fwhm * fwhm - inst * inst
        if b2 <= 0:
            return float("nan")
        fwhm = np.sqrt(b2)
    return float(scherrer_size_nm(two_theta_deg, fwhm, k=k))
