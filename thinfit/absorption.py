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
    exciton: bool = False    # add a Gaussian excitonic band [A_x, E_x, s_x]
    scatter: bool = False    # add Rayleigh-like scattering s (E / E_max)^4

    def __post_init__(self):
        order = np.argsort(self.E)
        self.E = np.asarray(self.E, float)[order]
        self.y = np.asarray(self.y, float)[order]
        if self.sigma is None:
            # robust noise estimate from second differences
            d2 = np.diff(self.y, 2)
            self.sigma = max(1.4826 * np.median(np.abs(d2 - np.median(d2))) / np.sqrt(6), 1e-12)
        e0, e1 = float(self.E.min()), float(self.E.max())
        ymax, ymin = float(self.y.max()), float(self.y.min())
        yr = ymax - ymin + 1e-12
        c_max = 5.0 * yr * e1 / max(e1 - e0, 1e-3) ** self.m
        self.labels = ["Eg", "Eu", "C", "b"]
        lo = [e0, self.eu_bounds[0], 0.0, ymin - 0.5 * yr]
        hi = [e1, self.eu_bounds[1], c_max, ymin + 0.5 * yr]
        if self.exciton:
            self.labels += ["A_x", "E_x", "s_x"]
            lo += [0.0, e0, 0.01]
            hi += [yr, e1, 0.15]
        if self.scatter:
            self.labels += ["s_scat"]
            lo += [0.0]
            hi += [yr]
        self.lower, self.upper = np.array(lo), np.array(hi)
        self.dim = len(self.labels)
        self.e_max = e1

    def simulate(self, p, E=None):
        E = self.E if E is None else E
        eg, eu, c, b = p[:4]
        out = tauc_urbach_alpha(E, eg, eu, c, self.m) + b
        k = 4
        if self.exciton:
            ax, ex, sx = p[k:k + 3]
            out = out + ax * np.exp(-0.5 * ((E - ex) / sx) ** 2)
            k += 3
        if self.scatter:
            out = out + p[k] * (E / self.e_max) ** 4
        return out

    def residuals(self, p):
        return (self.simulate(p) - self.y) / self.sigma

    def objective(self, p):
        r = self.residuals(p)
        return float(r @ r)

    def reduced_chi2(self, p):
        return self.objective(p) / max(len(self.y) - self.dim, 1)

    def bic(self, p):
        """Bayesian information criterion, for choosing m or extra terms."""
        return self.objective(p) + self.dim * np.log(len(self.y))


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


# ---------------------------------------------------------------------------
# Further tangent conventions (study 7). Our own implementations, inspired by
# Suram et al. (2016) and Makula et al. (2018); they are not reproductions.
# ---------------------------------------------------------------------------
def _tauc_curve(E, alpha, m):
    E = np.asarray(E, float)
    order = np.argsort(E)
    E, alpha = E[order], np.asarray(alpha, float)[order]
    return E, alpha, np.clip(alpha * E, 0.0, None) ** (1.0 / m)


def tauc_fixed_range(E, alpha, m=0.5, lo=0.2, hi=0.7):
    """T2: straight line through the Tauc points between lo and hi of the value at the top.

    The minimum of the spectrum is subtracted first. Returns (Eg, number of points used);
    Eg is nan if fewer than 3 points qualify or the slope is not positive.
    """
    E, alpha, _ = _tauc_curve(E, alpha, m)
    t = np.clip((alpha - alpha.min()) * E, 0.0, None) ** (1.0 / m)
    top = t[-1]  # value at the highest energy
    sel = (t >= lo * top) & (t <= hi * top)
    if sel.sum() < 3 or top <= 0:
        return np.nan, int(sel.sum())
    slope, intercept = np.polyfit(E[sel], t[sel], 1)
    return (-intercept / slope if slope > 0 else np.nan), int(sel.sum())


def _linear_segments(x, y, r2_min=0.990, min_split=5):
    """Split [0, n) recursively at the point farthest from the end-to-end chord until every
    segment has R^2 >= r2_min; segments shorter than 2*min_split are not split further."""
    out = []

    def r2(i0, i1):
        xs, ys = x[i0:i1], y[i0:i1]
        if i1 - i0 < 3 or np.ptp(ys) == 0:
            return 1.0
        a, b = np.polyfit(xs, ys, 1)
        ss_res = np.sum((ys - (a * xs + b)) ** 2)
        ss_tot = np.sum((ys - ys.mean()) ** 2)
        return 1.0 - ss_res / ss_tot

    def split(i0, i1):
        if r2(i0, i1) >= r2_min or i1 - i0 < 2 * min_split:
            out.append((i0, i1))
            return
        x0, x1, y0, y1 = x[i0], x[i1 - 1], y[i0], y[i1 - 1]
        chord = y0 + (y1 - y0) * (x[i0:i1] - x0) / (x1 - x0)
        k = i0 + int(np.argmax(np.abs(y[i0:i1] - chord)))
        k = min(max(k, i0 + min_split), i1 - min_split)  # keep both halves >= min_split
        split(i0, k)
        split(k, i1)

    split(0, len(x))
    return sorted(out)


def tauc_segmented(E, alpha, m=0.5, window=11, polyorder=2, r2_min=0.990, min_points=10,
                   min_split=5):
    """T3: segmented Tauc analysis with a baseline line.

    The Tauc curve is smoothed (Savitzky-Golay), split into linear segments (R^2 >= r2_min),
    the steepest segment with >= min_points points is the Tauc segment, the segment just
    below it in energy is the baseline, and Eg is where the two lines cross. Without a
    usable baseline segment, Eg is the x-intercept of the Tauc line.
    Returns (Eg, info dict).
    """
    from scipy.signal import savgol_filter
    E, alpha, t = _tauc_curve(E, alpha, m)
    ts = savgol_filter(t, window, polyorder)
    segs = _linear_segments(E, ts, r2_min=r2_min, min_split=min_split)
    lines = [np.polyfit(E[i0:i1], ts[i0:i1], 1) for i0, i1 in segs]
    cand = [j for j, (i0, i1) in enumerate(segs) if i1 - i0 >= min_points and lines[j][0] > 0]
    info = {"n_segments": len(segs), "baseline": False, "tauc_points": 0}
    if not cand:
        return np.nan, info
    j = max(cand, key=lambda k: lines[k][0])
    a_t, b_t = lines[j]
    info["tauc_points"] = segs[j][1] - segs[j][0]
    if j > 0 and lines[j - 1][0] < a_t:
        a_b, b_b = lines[j - 1]
        info["baseline"] = True
        return (b_b - b_t) / (a_t - a_b), info
    return -b_t / a_t, info
