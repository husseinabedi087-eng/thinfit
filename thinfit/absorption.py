"""P2: joint Tauc–Urbach model of the whole absorption edge.

Above the junction energy E_t the Tauc law holds,
    alpha(E) = C (E - Eg)^m / E          (m = 1/2 direct allowed, 2 indirect allowed)
Below E_t an Urbach tail takes over,
    alpha(E) = alpha(E_t) exp((E - E_t) / Eu).
E_t is fixed by requiring alpha and d(ln alpha)/dE to be continuous:
    m/d - 1/(Eg + d) = 1/Eu,   d = E_t - Eg > 0,
which has the closed-form positive root used in `junction_offset`.
The fitted parameters are p = [Eg, Eu, C, b] with b a flat scattering offset.
"""
from dataclasses import dataclass
import numpy as np

H_C_EV_NM = 1239.84193  # photon energy (eV) = 1239.84 / wavelength (nm)


def wavelength_to_energy(lam_nm):
    return H_C_EV_NM / np.asarray(lam_nm, float)


def junction_offset(eg, eu, m):
    """d = E_t - Eg from continuity of alpha and its log-derivative."""
    b = eg + eu * (1.0 - m)
    return 0.5 * (-b + np.sqrt(b * b + 4.0 * eu * m * eg))


def tauc_urbach_alpha(E, eg, eu, c, m=0.5):
    E = np.asarray(E, float)
    d = junction_offset(eg, eu, m)
    et = eg + d
    alpha_t = c * d ** m / et
    above = c * np.clip(E - eg, 0.0, None) ** m / E
    below = alpha_t * np.exp((E - et) / eu)
    return np.where(E >= et, above, below)


@dataclass
class AbsorptionEdgeModel:
    E: np.ndarray            # photon energy (eV)
    y: np.ndarray            # alpha (cm^-1) or absorbance; any linear scale
    m: float = 0.5           # Tauc exponent
    sigma: float = None      # noise level of y; estimated if None
    eu_bounds: tuple = (0.005, 0.5)

    def __post_init__(self):
        order = np.argsort(self.E)
        self.E = np.asarray(self.E, float)[order]
        self.y = np.asarray(self.y, float)[order]
        if self.sigma is None:
            # robust noise estimate from second differences
            d2 = np.diff(self.y, 2)
            self.sigma = max(1.4826 * np.median(np.abs(d2 - np.median(d2))) / np.sqrt(6), 1e-12)
        self.dim = 4
        self.labels = ["Eg", "Eu", "C", "b"]
        e0, e1 = float(self.E.min()), float(self.E.max())
        ymax, ymin = float(self.y.max()), float(self.y.min())
        yr = ymax - ymin + 1e-12
        c_max = 5.0 * yr * e1 / max(e1 - e0, 1e-3) ** self.m
        self.lower = np.array([e0, self.eu_bounds[0], 0.0, ymin - 0.5 * yr])
        self.upper = np.array([e1, self.eu_bounds[1], c_max, ymin + 0.5 * yr])

    def simulate(self, p, E=None):
        E = self.E if E is None else E
        eg, eu, c, b = p
        return tauc_urbach_alpha(E, eg, eu, c, self.m) + b

    def residuals(self, p):
        return (self.simulate(p) - self.y) / self.sigma

    def objective(self, p):
        r = self.residuals(p)
        return float(r @ r)

    def reduced_chi2(self, p):
        return self.objective(p) / max(len(self.y) - self.dim, 1)


# ---------------------------------------------------------------------------
# Conventional analyses, used as baselines in the comparison
# ---------------------------------------------------------------------------
def classic_tauc(E, alpha, m=0.5, half_window=8, smooth=7):
    """Tangent at the point of maximum slope of (alpha E)^(1/m) vs E.

    Mimics the usual manual practice. Returns Eg, or nan if the slope is not positive.
    """
    E = np.asarray(E, float)
    order = np.argsort(E)
    E, alpha = E[order], np.asarray(alpha, float)[order]
    t = np.clip(alpha * E, 0.0, None) ** (1.0 / m)
    ts = np.convolve(t, np.ones(smooth) / smooth, mode="same")
    k = int(np.argmax(np.gradient(ts, E)[smooth:-smooth])) + smooth
    sl = slice(max(k - half_window, 0), min(k + half_window + 1, len(E)))
    slope, intercept = np.polyfit(E[sl], t[sl], 1)
    return -intercept / slope if slope > 0 else np.nan


def classic_urbach(E, alpha, eg_estimate, tail_window=(0.25, 0.05)):
    """Eu from a straight-line fit of ln(alpha) in [Eg - a, Eg - b]."""
    E = np.asarray(E, float)
    alpha = np.asarray(alpha, float)
    sel = (E > eg_estimate - tail_window[0]) & (E < eg_estimate - tail_window[1]) & (alpha > 0)
    if sel.sum() < 4:
        return np.nan
    slope, _ = np.polyfit(E[sel], np.log(alpha[sel]), 1)
    return 1.0 / slope if slope > 0 else np.nan
