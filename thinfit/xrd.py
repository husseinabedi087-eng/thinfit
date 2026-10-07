"""P1: multi-peak XRD profile model posed as a bounded optimization problem.

Three width models, from least to most physically constrained:

* "free"        every peak has its own FWHM and Lorentzian fraction eta.
                Per peak: [x0, h, w, eta]
* "shared_eta"  every peak has its own FWHM; eta is shared within a phase.
                Per peak: [x0, h, w]; per phase: [eta]
* "wh"          widths follow Williamson-Hall within each phase,
                    beta(theta) cos(theta) = K lambda / D + 4 eps sin(theta),
                so D (nm), eps and eta are fitted per phase and size/strain come
                straight out of the whole-pattern fit.
                Per peak: [x0, h]; per phase: [D, eps, eta]

Vector layout: [per-peak block ..., per-phase block ..., background b_0..b_k].
x0 = 2-theta of Ka1 (deg); h = Ka1 height (counts); w = FWHM (deg).
Widths are sample broadening. If `instrument=(U, V, W)` is given, each peak is
rendered with FWHM_total = sqrt(w_sample^2 + w_inst^2), w_inst from Caglioti
(a Gaussian-quadrature approximation); otherwise the data must already be corrected.
"""
from dataclasses import dataclass, field
import numpy as np

from .profiles import (pseudo_voigt, ka2_position, chebyshev_background,
                       caglioti_fwhm, KA2_RATIO, CU_KA1)

PEAK_KEYS = ("x0", "height", "fwhm", "eta")
WIDTH_MODELS = ("free", "shared_eta", "wh")
OBJECTIVES = ("neyman", "deviance")
MODEL_FLOOR = 1e-6  # counts; keeps ln(y/m) finite where a trial background dips below zero


def wh_fwhm_deg(two_theta_deg, d_nm, eps, wavelength_nm=CU_KA1 / 10.0, k=0.9):
    """FWHM (deg 2-theta) implied by crystallite size D and microstrain eps."""
    theta = np.deg2rad(two_theta_deg) / 2.0
    beta = (k * wavelength_nm / d_nm + 4.0 * eps * np.sin(theta)) / np.cos(theta)
    return np.rad2deg(beta)


@dataclass
class XRDModel:
    x: np.ndarray                 # 2-theta grid (deg)
    y: np.ndarray                 # measured counts
    windows: list                 # [(lo, hi), ...] allowed 2-theta range per peak
    phases: list = None           # phase index per peak (default: one phase)
    width_model: str = "free"
    bg_order: int = 2             # Chebyshev order of the background
    with_ka2: bool = True
    fwhm_bounds: tuple = (0.02, 1.5)      # deg, for "free"/"shared_eta"
    size_bounds: tuple = (3.0, 500.0)     # nm, for "wh"
    strain_bounds: tuple = (0.0, 0.01)    # for "wh"
    instrument: tuple = None              # Caglioti (U, V, W) in deg^2, known from a standard
    labels: list = field(default=None)
    objective_type: str = "neyman"        # "neyman" chi2 or Poisson "deviance"

    def __post_init__(self):
        if self.width_model not in WIDTH_MODELS:
            raise ValueError(f"width_model must be one of {WIDTH_MODELS}")
        if self.objective_type not in OBJECTIVES:
            raise ValueError(f"objective_type must be one of {OBJECTIVES}")
        self.x = np.asarray(self.x, float)
        self.y = np.asarray(self.y, float)
        self.n_peaks = len(self.windows)
        self.phases = np.zeros(self.n_peaks, int) if self.phases is None else np.asarray(self.phases, int)
        self.n_phases = int(self.phases.max()) + 1
        self.per_peak = {"free": 4, "shared_eta": 3, "wh": 2}[self.width_model]
        self.per_phase = {"free": 0, "shared_eta": 1, "wh": 3}[self.width_model]
        self.n_bg = self.bg_order + 1
        self.dim = self.per_peak * self.n_peaks + self.per_phase * self.n_phases + self.n_bg
        self.x_min, self.x_max = float(self.x.min()), float(self.x.max())
        self.sigma = np.sqrt(np.maximum(self.y, 1.0))  # Poisson weights
        if self.labels is None:
            self.labels = [f"peak{i + 1}" for i in range(self.n_peaks)]
        self.lower, self.upper = self._bounds()

    # ------------------------------------------------------------------ bounds
    def _bounds(self):
        ymax = float(self.y.max())
        lo, hi = [], []
        for (wlo, whi) in self.windows:
            lo += [wlo, 0.0]
            hi += [whi, 1.5 * ymax]
            if self.width_model in ("free", "shared_eta"):
                lo.append(self.fwhm_bounds[0]); hi.append(self.fwhm_bounds[1])
            if self.width_model == "free":
                lo.append(0.0); hi.append(1.0)
        for _ in range(self.n_phases):
            if self.width_model == "shared_eta":
                lo.append(0.0); hi.append(1.0)
            elif self.width_model == "wh":
                lo += [self.size_bounds[0], self.strain_bounds[0], 0.0]
                hi += [self.size_bounds[1], self.strain_bounds[1], 1.0]
        span = float(np.percentile(self.y, 95) - np.percentile(self.y, 5)) + 1.0
        base = float(np.percentile(self.y, 10))
        lo.append(base - span); hi.append(base + span)
        for _ in range(self.bg_order):
            lo.append(-span); hi.append(span)
        return np.array(lo), np.array(hi)

    # ------------------------------------------------------------------ (un)packing
    def split(self, p):
        p = np.asarray(p, float)
        a = self.per_peak * self.n_peaks
        b = a + self.per_phase * self.n_phases
        return (p[:a].reshape(self.n_peaks, self.per_peak),
                p[a:b].reshape(self.n_phases, self.per_phase), p[b:])

    def peak_params(self, p):
        """(n_peaks, 4) array of [x0, h, fwhm, eta] whatever the width model."""
        pk, ph, _ = self.split(p)
        out = np.zeros((self.n_peaks, 4))
        out[:, :2] = pk[:, :2]
        if self.width_model == "free":
            out[:, 2:] = pk[:, 2:]
        elif self.width_model == "shared_eta":
            out[:, 2] = pk[:, 2]
            out[:, 3] = ph[self.phases, 0]
        else:
            d, eps, eta = ph[self.phases].T
            out[:, 2] = wh_fwhm_deg(pk[:, 0], d, eps)
            out[:, 3] = eta
        return out

    def phase_params(self, p):
        _, ph, _ = self.split(p)
        return ph

    def pack(self, peaks, bg, phase_eta=None, phase_d=None, phase_eps=None):
        """Build a parameter vector from physical values (used for ground truth)."""
        peaks = np.asarray(peaks, float)
        if self.width_model == "free":
            pk, ph = peaks, np.zeros((0,))
        elif self.width_model == "shared_eta":
            pk, ph = peaks[:, :3], np.asarray(phase_eta, float)
        else:
            pk = peaks[:, :2]
            ph = np.column_stack([phase_d, phase_eps, phase_eta]).ravel()
        return np.concatenate([pk.ravel(), np.ravel(ph), np.asarray(bg, float)])

    # ------------------------------------------------------------------ model
    def simulate(self, p, x=None):
        x = self.x if x is None else x
        _, _, bg = self.split(p)
        out = chebyshev_background(x, bg, self.x_min, self.x_max)
        for x0, h, w, eta in self.peak_params(p):  # a loop beats a stacked array here
            if self.instrument is not None:
                w = np.sqrt(w * w + caglioti_fwhm(x0, *self.instrument) ** 2)
            out += pseudo_voigt(x, x0, h, w, eta)
            if self.with_ka2:
                out += pseudo_voigt(x, ka2_position(x0), KA2_RATIO * h, w, eta)
        return out

    def residuals(self, p):
        """Residual vector whose sum of squares is the objective (for least-squares solvers).

        "neyman":   (m - y) / sqrt(max(y, 1))
        "deviance": sign(m - y) sqrt(d_i), d_i = 2 (m - y + y ln(y / m)), y ln(y / m) = 0 at y = 0
        """
        m = self.simulate(p)
        if self.objective_type == "neyman":
            return (m - self.y) / self.sigma
        m = np.maximum(m, MODEL_FLOOR)
        y = self.y
        ylog = np.where(y > 0, y * np.log(np.where(y > 0, y, 1.0) / m), 0.0)
        d = 2.0 * (m - y + ylog)
        return np.sign(m - y) * np.sqrt(np.maximum(d, 0.0))

    def objective(self, p):
        """Neyman chi-square or Poisson deviance; the scalar the metaheuristics minimize."""
        r = self.residuals(p)
        return float(r @ r)

    def reduced_chi2(self, p):
        """Objective per degree of freedom (chi2/dof, or deviance/dof)."""
        return self.objective(p) / max(len(self.y) - self.dim, 1)

    def peak_table(self, p):
        """Peaks in model order, as dicts. Windows keep each peak's identity."""
        return [dict(zip(PEAK_KEYS, row)) for row in self.peak_params(p)]
