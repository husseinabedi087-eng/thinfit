"""Peak-shape and background functions for XRD profile fitting."""
import numpy as np

# Cu K-alpha wavelengths (Angstrom); Holzer et al. (1997) values
CU_KA1 = 1.540593
CU_KA2 = 1.544414
KA2_RATIO = 0.5  # I(Ka2)/I(Ka1)


def pseudo_voigt(x, x0, height, fwhm, eta):
    """Pseudo-Voigt with a shared FWHM.

    eta = 0 -> pure Gaussian, eta = 1 -> pure Lorentzian.
    `height` is the peak maximum (at x0).
    """
    dx = (x - x0) / fwhm
    gauss = np.exp(-4.0 * np.log(2.0) * dx * dx)
    lorentz = 1.0 / (1.0 + 4.0 * dx * dx)
    return height * (eta * lorentz + (1.0 - eta) * gauss)


def split_pseudo_voigt(x, x0, height, fwhm_left, fwhm_right, eta):
    """Asymmetric peak: left and right halves have their own half-widths."""
    left = pseudo_voigt(x, x0, height, fwhm_left, eta)
    right = pseudo_voigt(x, x0, height, fwhm_right, eta)
    return np.where(x < x0, left, right)


def caglioti_fwhm(two_theta_deg, u, v, w):
    """Instrumental FWHM (deg) from the Caglioti relation FWHM^2 = U tan^2 + V tan + W."""
    t = np.tan(np.deg2rad(two_theta_deg) / 2.0)
    return np.sqrt(np.clip(u * t * t + v * t + w, 1e-12, None))


def ka2_position(two_theta_ka1, lam1=CU_KA1, lam2=CU_KA2):
    """2-theta (deg) of the Ka2 component for a Ka1 peak at `two_theta_ka1` (deg)."""
    theta1 = np.deg2rad(two_theta_ka1) / 2.0
    s = np.clip(lam2 / lam1 * np.sin(theta1), -1.0, 1.0)
    return 2.0 * np.rad2deg(np.arcsin(s))


def chebyshev_background(x, coeffs, x_min, x_max):
    """Chebyshev polynomial background on x mapped to [-1, 1]."""
    u = 2.0 * (x - x_min) / (x_max - x_min) - 1.0
    return np.polynomial.chebyshev.chebval(u, coeffs)
