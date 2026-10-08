"""Semi-real overlap data from measured powder patterns (study 8).

Measured patterns are combined in count space so that Poisson statistics are kept:
  * rebinning sums adjacent bins (a sum of Poisson counts is Poisson);
  * shifts are whole grid steps (no interpolation of counts);
  * the relative height of two patterns is set by binomial thinning (a thinned
    Poisson count is Poisson with the mean scaled by p).
CagliotiPairModel fits peaks whose FWHM follows a given Caglioti function
FWHM^2 = U tan^2(theta) + V tan(theta) + W per peak (e.g. one function per phase).
"""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import least_squares

from .xrd import XRDModel
from .profiles import caglioti_fwhm


def load_rruff_xy(path):
    """Two-column '2theta, counts' file with '##' header lines (RRUFF XY format)."""
    x, y = [], []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("##"):
                continue
            a, b = line.split(",")[:2]
            x.append(float(a))
            y.append(float(b))
    return np.array(x), np.array(y)


def rebin_sum(x, y, factor):
    """Sum `factor` adjacent bins (Poisson-preserving); x becomes the mean of the merged bins."""
    n = (len(x) // factor) * factor
    return x[:n].reshape(-1, factor).mean(axis=1), y[:n].reshape(-1, factor).sum(axis=1)


def shift_counts(x, y, steps):
    """Shift a pattern by a whole number of grid steps (positive = to higher 2-theta).

    Returns the overlap of the shifted pattern with the original grid: (x, y_shifted) where
    y_shifted[i] is the count that was measured at x[i - steps]. No interpolation.
    """
    steps = int(steps)
    if steps >= 0:
        return x[steps:], y[:len(y) - steps]
    return x[:steps], y[-steps:]


def binomial_thin(counts, p, rng):
    """Keep each count with probability p (Poisson(mu) -> Poisson(p mu))."""
    return rng.binomial(np.asarray(counts, np.int64), p).astype(float)


def fit_caglioti(two_theta, fwhm, weights=None):
    """Least-squares U, V, W of FWHM^2 = U tan^2 + V tan + W (deg^2) through measured widths."""
    t = np.tan(np.deg2rad(np.asarray(two_theta, float)) / 2.0)
    f2 = np.asarray(fwhm, float) ** 2
    w = np.ones_like(t) if weights is None else np.asarray(weights, float)

    def res(p):
        return w * (p[0] * t * t + p[1] * t + p[2] - f2)

    r = least_squares(res, x0=[0.0, 0.0, float(np.median(f2))])
    return tuple(float(v) for v in r.x)


@dataclass
class CagliotiPairModel(XRDModel):
    """Peaks with FWHM fixed by a Caglioti function per peak; per peak [x0, h, eta] + background."""
    caglioti: list = None   # [(U, V, W), ...], one per peak

    def __post_init__(self):
        super().__post_init__()  # width_model "free" sets x, y, weights, labels, ...
        if self.caglioti is None or len(self.caglioti) != self.n_peaks:
            raise ValueError("caglioti needs one (U, V, W) per peak")
        self.per_peak, self.per_phase = 3, 0
        self.dim = 3 * self.n_peaks + self.n_bg
        lo, hi = super()._bounds()  # free layout: [x0, h, w, eta] per peak + background
        keep = np.ones(len(lo), bool)
        keep[[4 * i + 2 for i in range(self.n_peaks)]] = False  # drop the width entries
        self.lower, self.upper = lo[keep], hi[keep]

    def peak_params(self, p):
        pk, _, _ = self.split(p)
        out = np.zeros((self.n_peaks, 4))
        out[:, :2] = pk[:, :2]
        out[:, 2] = [caglioti_fwhm(x0, *uvw) for x0, uvw in zip(pk[:, 0], self.caglioti)]
        out[:, 3] = pk[:, 2]
        return out
