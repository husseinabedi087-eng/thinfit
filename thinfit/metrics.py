"""Metrics: optimization quality and parameter recovery against ground truth."""
import numpy as np


def _sorted_peaks(model, p):
    pk = model.peak_params(p)
    return pk[np.argsort(pk[:, 0])]


def xrd_recovery(model, p_fit, p_true):
    """Per-peak errors after matching peaks by 2-theta order.

    Matching by order removes label switching between overlapping windows.
    """
    fit, tru = _sorted_peaks(model, p_fit), _sorted_peaks(model, p_true)
    return {
        "pos_err_deg": np.abs(fit[:, 0] - tru[:, 0]),
        "height_rel_err": np.abs(fit[:, 1] - tru[:, 1]) / tru[:, 1],
        "fwhm_rel_err": np.abs(fit[:, 2] - tru[:, 2]) / tru[:, 2],
        "eta_abs_err": np.abs(fit[:, 3] - tru[:, 3]),
    }


def recovered(model, p_fit, p_true, fwhm_tol=0.05, pos_tol=0.02):
    """Physics success: every FWHM within 5 % and every position within 0.02 deg."""
    rec = xrd_recovery(model, p_fit, p_true)
    return bool(np.all(rec["fwhm_rel_err"] < fwhm_tol) and np.all(rec["pos_err_deg"] < pos_tol))


def reached_minimum(chi2, chi2_best, tol=1.0):
    """Optimization success: chi-square within `tol` of the best value any method found.

    Delta chi2 = 1 is the usual one-parameter 68 % confidence threshold, so a fit
    inside it is statistically indistinguishable from the best-known minimum.
    """
    return bool(chi2 - chi2_best <= tol)


def scherrer_size_nm(two_theta_deg, fwhm_deg, wavelength_nm=0.1540593, k=0.9):
    theta = np.deg2rad(two_theta_deg) / 2.0
    return k * wavelength_nm / (np.deg2rad(fwhm_deg) * np.cos(theta))
