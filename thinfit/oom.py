"""Out-of-model data generators (JAP revision step 7).

The fitted models stay the paper's: pseudo-Voigt peaks with Williamson-Hall widths (whole
pattern) or free widths (isolated pair), a Chebyshev background, Ka2 at half height with the same
shape, and, for the remedied fits, a Caglioti instrument added in quadrature. The generators here
produce data from functions OUTSIDE that family:

XRD
  * sample profiles: true Voigt (scipy.special.voigt_profile), Lorentzian FWHM from the crystallite
    size, beta_L = K lambda / (D cos theta), Gaussian FWHM from the microstrain,
    beta_G = 4 eps tan theta (both in radians of 2-theta); or Pearson VII with one exponent for all
    reflections and the Williamson-Hall FWHM.
  * an instrument profile built by numerical convolution: the Cu Ka emission spectrum as four
    Lorentzians (Ka11, Ka12, Ka21, Ka22; energies, FWHM and areas from Table IV of
    M. H. Mendenhall et al., "High-precision measurement of the X-ray Cu Ka spectrum",
    J. Phys. B 50, 115004 (2017)), a receiving-slit box, and the axial-divergence asymmetry of
    L. W. Finger, D. E. Cox and A. P. Jephcoat, J. Appl. Cryst. 27, 892 (1994).
  * a background with an amorphous-glass halo plus a smooth Gaussian-process component.
  * a LaB6 pattern made with the same instrument, from which a practitioner fits a Caglioti function.

Optics
  * a single absorbing film on a thick glass substrate, normal incidence: the film is coherent
    (transfer matrix), the substrate incoherent. Complex index n + ik with Cauchy n and
    k = alpha lambda / (4 pi) from a Tauc-Urbach-plus-exciton alpha(E).

Profiles are tabulated on a fine offset grid around each reflection, convolved with FFTs and
interpolated to the measurement grid (point sampling, as the fitted model is).
"""
import numpy as np
from scipy.signal import fftconvolve
from scipy.special import voigt_profile

from .profiles import CU_KA1, KA2_RATIO, ka2_position, pseudo_voigt, chebyshev_background
from .xrd import wh_fwhm_deg
from .absorption import tauc_urbach_alpha, wavelength_to_energy, H_C_EV_NM
from .synth import ZNO_PEAKS, PBS_PEAKS

LN2 = np.log(2.0)
_trapz = getattr(np, "trapezoid", None) or np.trapz
K_SCHERRER = 0.9
LAM_NM = CU_KA1 / 10.0

# ---------------------------------------------------------------------------- sample profiles
def voigt_fwhm_from_components(fwhm_l, fwhm_g):
    """Olivero-Longbothum approximation (0.02 %); used only as a starting guess."""
    return 0.5346 * fwhm_l + np.sqrt(0.2166 * fwhm_l ** 2 + fwhm_g ** 2)


def voigt(u, fwhm_l, fwhm_g):
    """Area-normalized Voigt in the variable u (same units as the widths)."""
    sigma = fwhm_g / (2.0 * np.sqrt(2.0 * LN2))
    gamma = fwhm_l / 2.0
    return voigt_profile(u, sigma, gamma)


def pearson7(u, fwhm, m):
    """Area-normalized Pearson VII with FWHM `fwhm` and exponent m (m -> inf: Gaussian, m = 1:
    Lorentzian)."""
    a = 4.0 * (2.0 ** (1.0 / m) - 1.0) / fwhm ** 2
    from scipy.special import gammaln
    norm = np.sqrt(a / np.pi) * np.exp(gammaln(m) - gammaln(m - 0.5))
    return norm * (1.0 + a * u * u) ** (-m)


def measure_width(u, f):
    """Numerical FWHM (linear interpolation at half maximum) and integral breadth (area / max)
    of a single-maximum profile tabulated on a uniform grid u."""
    u, f = np.asarray(u, float), np.asarray(f, float)
    i = int(np.argmax(f))
    half = 0.5 * f[i]
    left = np.flatnonzero(f[:i] < half)
    right = np.flatnonzero(f[i:] < half) + i
    if not len(left) or not len(right):
        return np.nan, np.nan
    j, k = left[-1], right[0]
    xl = u[j] + (half - f[j]) * (u[j + 1] - u[j]) / (f[j + 1] - f[j])
    xr = u[k - 1] + (half - f[k - 1]) * (u[k] - u[k - 1]) / (f[k] - f[k - 1])
    area = _trapz(f, u)
    return float(xr - xl), float(area / f[i])


def voigt_components_for(fwhm, eta):
    """(fwhm_l, fwhm_g) of the Voigt whose numerical FWHM is `fwhm` and whose Lorentzian share
    matches a pseudo-Voigt mixing parameter eta through the Thompson-Cox-Hastings relation
    eta = 1.36603 q - 0.47719 q^2 + 0.11116 q^3, q = fwhm_l / fwhm."""
    from scipy.optimize import brentq
    q = brentq(lambda q: 1.36603 * q - 0.47719 * q * q + 0.11116 * q ** 3 - eta, 1e-9, 1.0)
    fl = q * fwhm
    u = np.linspace(-6 * fwhm, 6 * fwhm, 24001)

    def g(fg):
        return measure_width(u, voigt(u, fl, fg))[0] - fwhm
    fg = brentq(g, 1e-6 * fwhm, 2.0 * fwhm)
    return fl, fg


def wh_components_deg(two_theta, d_nm, eps):
    """Lorentzian (size) and Gaussian (strain) FWHM in deg 2-theta for the Voigt generator."""
    th = np.deg2rad(np.asarray(two_theta, float)) / 2.0
    fl = np.rad2deg(K_SCHERRER * LAM_NM / (np.asarray(d_nm, float) * np.cos(th)))
    fg = np.rad2deg(4.0 * np.asarray(eps, float) * np.tan(th))
    return fl, fg


# ---------------------------------------------------------------------------- instrument
# Mendenhall et al. (2017), Table IV: component, energy (eV), FWHM (eV), area (relative)
CU_KA_LINES = (("Ka11", 8047.8254, 2.275, 3.91), ("Ka12", 8045.2956, 2.915, 0.474),
               ("Ka21", 8028.0503, 2.529, 1.53), ("Ka22", 8026.5386, 3.274, 0.754))
KA1_TOP_EV = 8047.8162   # maximum of the Ka1 multi-Lorentzian (same table); defines lambda = CU_KA1


class Instrument:
    """Bragg-Brentano instrument: Cu Ka emission (4 Lorentzians) x receiving slit x FCJ axial
    divergence. Lengths in mm. FCJ: S = half height of the sample, H = half height of the
    receiving slit, L = goniometer radius (only the ratios S/L, H/L enter)."""

    def __init__(self, radius=240.0, slit_mm=0.3, s_half=3.6, h_half=6.0, lines=CU_KA_LINES):
        self.radius, self.slit_mm, self.s_half, self.h_half = radius, slit_mm, s_half, h_half
        self.lines = lines

    @property
    def slit_deg(self):
        return float(np.rad2deg(self.slit_mm / self.radius))

    def emission(self, u, two_theta):
        """Emission spectrum mapped to 2-theta offsets u (deg) from the Ka1 position `two_theta`
        (the 2-theta of lambda = CU_KA1, which the fitted model uses); area-normalized to the
        total line area; Ka2/Ka1 area ratio as in the table (0.52)."""
        th = np.deg2rad(two_theta) / 2.0
        out = np.zeros_like(u)
        for _, e, w, a in self.lines:
            lam = CU_KA1 * KA1_TOP_EV / e
            s = np.clip(lam / CU_KA1 * np.sin(th), -1, 1)
            c = 2.0 * np.rad2deg(np.arcsin(s)) - two_theta          # line centre offset (deg)
            fw = np.rad2deg(2.0 * np.tan(th) * w / e)                 # FWHM in deg 2-theta
            out += a * (fw / (2 * np.pi)) / ((u - c) ** 2 + (fw / 2) ** 2)
        return out / sum(a for *_, a in self.lines)

    def fcj(self, u, two_theta, n_sub=40000):
        """FCJ axial-divergence weight (2-theta < 90 deg), returned as bin masses on the uniform grid u
        (deg offsets from the peak) divided by the step, so it integrates to 1.

        phi = observed angle, 2theta = peak; h(phi) = L sqrt(cos^2 phi / cos^2 2theta - 1);
        phi_min = acos(cos 2theta sqrt(((H + S)/L)^2 + 1)), phi_infl = acos(cos 2theta sqrt(((H - S)/L)^2 + 1));
        W = H + S - h for phi_min <= phi < phi_infl, W = 2 min(H, S) for phi_infl <= phi <= 2theta;
        density ~ L W / (2 H S h cos phi). Sampled in s = sqrt(2theta - phi), which removes the
        integrable 1/sqrt singularity at the peak."""
        if not 0 < two_theta < 90:
            raise ValueError("FCJ implemented for 2-theta < 90 deg")
        L, H, S = self.radius, self.h_half, self.s_half
        tt = np.deg2rad(two_theta)
        c2 = np.cos(tt)
        phi_min = np.arccos(np.clip(c2 * np.sqrt(((H + S) / L) ** 2 + 1), -1, 1))
        phi_infl = np.arccos(np.clip(c2 * np.sqrt(((H - S) / L) ** 2 + 1), -1, 1))
        smax = np.sqrt(tt - phi_min)
        ds = smax / n_sub
        s = (np.arange(n_sub) + 0.5) * ds
        phi = tt - s * s
        h = L * np.sqrt(np.clip(np.cos(phi) ** 2 / c2 ** 2 - 1.0, 0, None))
        W = np.where(phi < phi_infl, H + S - h, 2 * min(H, S))
        W = np.clip(W, 0, None)
        dens = L * W / (2 * H * S * np.maximum(h, 1e-300) * np.cos(phi))   # per rad of phi
        w = dens * 2 * s * ds                                               # mass per sub-interval
        off = np.rad2deg(phi - tt)
        du = u[1] - u[0]
        idx = np.round((off - u[0]) / du).astype(int)
        keep = (idx >= 0) & (idx < len(u))
        out = np.bincount(idx[keep], weights=w[keep], minlength=len(u))
        return out / (out.sum() * du)

    def kernel(self, u, two_theta):
        """Full instrument profile on the grid u (area 1, includes Ka1 and Ka2)."""
        du = u[1] - u[0]
        box = (np.abs(u) <= self.slit_deg / 2).astype(float)
        box /= box.sum() * du
        k = fftconvolve(self.emission(u, two_theta), box, mode="same") * du
        k = fftconvolve(k, self.fcj(u, two_theta), mode="same") * du
        return k / (k.sum() * du)


def fine_grid(half=5.0, step=0.001):
    n = int(round(half / step))
    return np.arange(-n, n + 1) * step


def peak_on_grid(u, two_theta, sample, instrument=None):
    """Observed profile of one reflection on the offset grid u (area 1).

    sample: area-normalized sample profile on u (centred at 0, no Ka2).
    Without an instrument, Ka2 is added as in the fitted model (same shape, half height, at
    ka2_position); with an instrument the emission spectrum supplies both lines."""
    du = u[1] - u[0]
    if instrument is None:
        shift = ka2_position(two_theta) - two_theta
        ka2 = np.interp(u - shift, u, sample, left=0.0, right=0.0)
        f = (sample + KA2_RATIO * ka2) / (1 + KA2_RATIO)
    else:
        f = fftconvolve(sample, instrument.kernel(u, two_theta), mode="same") * du
    return f / (f.sum() * du)


def render_peaks(x, positions, heights, samples, u, instrument=None):
    """Sum of reflections on the measurement grid x. Each reflection is scaled so that its
    observed maximum equals `heights` (counts), comparable with the fitted model's heights."""
    y = np.zeros_like(x, dtype=float)
    for x0, h, s in zip(positions, heights, samples):
        f = peak_on_grid(u, x0, s, instrument)
        y += h / f.max() * np.interp(x - x0, u, f, left=0.0, right=0.0)
    return y


# ---------------------------------------------------------------------------- backgrounds
def gp_draw(x, rng, sd, length, step=0.25):
    """Smooth zero-mean Gaussian-process draw (squared-exponential kernel), drawn on a coarse grid
    and interpolated with a cubic spline."""
    from scipy.interpolate import CubicSpline
    xc = np.arange(x.min() - 2 * length, x.max() + 2 * length + step, step)
    d = xc[:, None] - xc[None, :]
    cov = sd ** 2 * np.exp(-0.5 * (d / length) ** 2) + 1e-8 * sd ** 2 * np.eye(len(xc))
    z = np.linalg.cholesky(cov) @ rng.standard_normal(len(xc))
    return CubicSpline(xc, z)(x)


def realistic_background(x, rng, level=60.0, halo=(150.0, 22.0, 8.0), gp_sd=10.0, gp_length=3.0):
    """Flat level + amorphous-glass halo (Gaussian: height, centre, FWHM in deg) + GP component.
    Clipped at 5 counts so the expected counts stay positive."""
    hh, xc, fw = halo
    bg = level + hh * np.exp(-4 * LN2 * ((x - xc) / fw) ** 2) + gp_draw(x, rng, gp_sd, gp_length)
    return np.clip(bg, 5.0, None)


# ---------------------------------------------------------------------------- XRD data sets
SCENARIOS = {
    # name: (sample shape, instrument?, realistic background?)
    "V voigt": ("voigt", False, False),
    "P pearson7": ("pearson7", False, False),
    "I instrument": ("voigt", True, False),
    "B background": ("pv", False, True),
    "A all": ("voigt", True, True),
}
PV_ETA = (0.4, 0.6)          # pseudo-Voigt eta per phase (Study 2/4); sets the Voigt L/G share for the pair
P7_RANGE = (1.5, 3.0)


def _sample(u, shape, x0, fwhm_wh, d, eps, eta, m7):
    """(sample profile on u, true numerical FWHM, integral breadth)."""
    if shape == "voigt":
        fl, fg = wh_components_deg(x0, d, eps)
        f = voigt(u, fl, fg)
    elif shape == "pearson7":
        f = pearson7(u, fwhm_wh, m7)
    else:  # pseudo-Voigt (in-family shape), area-normalized numerically
        f = pseudo_voigt(u, 0.0, 1.0, fwhm_wh, eta)
        f = f / _trapz(f, u)
    w, ib = measure_width(u, f)
    return f, w, ib


def oom_pattern(scenario, rng, instrument=None, size_nm=(60.0, 30.0), strain=(1.0e-3, 2.0e-3),
                eta=PV_ETA, scale=3000.0, texture_002=8.0, pbs_fraction=0.5, bg_level=80.0,
                window_tol=0.30, position_jitter=0.08, step=0.02, two_theta=(24.0, 75.0), u=None):
    """Whole ZnO + PbS pattern (same reflections, intensities and windows as synth.full_pattern)
    from an out-of-model generator. Returns a dict usable by synth.pattern_model."""
    shape, with_inst, real_bg = SCENARIOS[scenario]
    u = fine_grid() if u is None else u
    x = np.arange(two_theta[0], two_theta[1] + step / 2, step)
    rows, labels, phases = [], [], []
    for ph, table in ((0, ZNO_PEAKS), (1, PBS_PEAKS)):
        for lab, pos, rel in table:
            boost = texture_002 if lab in ("ZnO(002)", "ZnO(004)") else 1.0
            rows.append([pos, rel * boost if ph == 0 else rel * pbs_fraction * 4.0])
            labels.append(lab)
            phases.append(ph)
    rows = np.array(rows, float)
    phases = np.array(phases)
    rows[:, 1] *= scale / rows[:, 1].max()
    nominal = rows[:, 0].copy()
    pos = nominal + rng.uniform(-position_jitter, position_jitter, len(rows))
    m7 = rng.uniform(*P7_RANGE, 2)                   # one Pearson VII exponent per phase (hkl-independent)
    d, e = np.asarray(size_nm)[phases], np.asarray(strain)[phases]
    w_wh = wh_fwhm_deg(pos, d, e)
    samples, w_true, ib_true = [], [], []
    for i in range(len(pos)):
        f, w, ib = _sample(u, shape, pos[i], w_wh[i], d[i], e[i], eta[phases[i]], m7[phases[i]])
        samples.append(f)
        w_true.append(w)
        ib_true.append(ib)
    if real_bg:
        bg = realistic_background(x, rng, level=bg_level)
    else:
        bg = chebyshev_background(x, [bg_level, -0.3 * bg_level, 0.1 * bg_level], x.min(), x.max())
    inst = instrument if with_inst else None
    clean = bg + render_peaks(x, pos, rows[:, 1], samples, u, inst)
    y = rng.poisson(np.clip(clean, 0, None)).astype(float)
    return dict(x=x, y=y, clean=clean, labels=labels, phases=phases,
                is_00l=np.array([lab in ("ZnO(002)", "ZnO(004)") for lab in labels]),
                windows=[(n - window_tol, n + window_tol) for n in nominal], true_pos=pos,
                true_height=rows[:, 1], true_fwhm_sample=np.array(w_true), true_ib_sample=np.array(ib_true),
                true_fwhm_wh=w_wh, size_nm=size_nm, strain=strain, d_c_axis=None, m7=m7,
                scenario=scenario)


def oom_pair(scenario, separation_fwhm, rng, instrument=None, fwhm=0.20, height=(400.0, 1200.0),
             eta=(0.5, 0.5), bg_level=60.0, window_tol=0.30, position_jitter=0.08, step=0.02,
             center=62.69, half_range=2.0, u=None):
    """Study 1 overlapping pair (same geometry, heights and windows) from an out-of-model generator.
    Both true sample profiles have numerical FWHM `fwhm`. Voigt: Lorentzian share from eta (TCH);
    Pearson VII: one exponent for both peaks. Realistic background: flat + GP (the glass halo at
    22 deg is negligible at 62 deg and is omitted)."""
    shape, with_inst, real_bg = SCENARIOS[scenario]
    u = fine_grid(half=3.0) if u is None else u
    x = np.arange(center - half_range, center + half_range + step / 2, step)
    sep = separation_fwhm * fwhm
    nominal = np.array([center - sep / 2, center + sep / 2])
    pos = np.sort(nominal + rng.uniform(-position_jitter, position_jitter, 2))
    m7 = float(rng.uniform(*P7_RANGE))
    samples, w_true, ib_true = [], [], []
    for i in range(2):
        if shape == "voigt":
            fl, fg = voigt_components_for(fwhm, eta[i])
            f = voigt(u, fl, fg)
        elif shape == "pearson7":
            f = pearson7(u, fwhm, m7)
        else:
            f = pseudo_voigt(u, 0.0, 1.0, fwhm, eta[i])
            f = f / _trapz(f, u)
        w, ib = measure_width(u, f)
        samples.append(f)
        w_true.append(w)
        ib_true.append(ib)
    if real_bg:
        bg = realistic_background(x, rng, level=bg_level, halo=(0.0, 22.0, 8.0), gp_sd=6.0)
    else:
        bg = chebyshev_background(x, [bg_level, -0.1 * bg_level, 0.05 * bg_level], x.min(), x.max())
    inst = instrument if with_inst else None
    clean = bg + render_peaks(x, pos, np.asarray(height, float), samples, u, inst)
    y = rng.poisson(np.clip(clean, 0, None)).astype(float)
    return dict(x=x, y=y, clean=clean, windows=[(n - window_tol, n + window_tol) for n in nominal],
                labels=["PbS(400)", "ZnO(103)"], true_pos=pos, true_height=np.asarray(height, float),
                true_fwhm_sample=np.array(w_true), true_ib_sample=np.array(ib_true), m7=m7,
                scenario=scenario)


# ---------------------------------------------------------------------------- LaB6 calibration
LAB6_A_NM = 0.41568260      # NIST SRM 660c certified lattice parameter
LAB6_N = (1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 14)          # h^2 + k^2 + l^2 with 2-theta < 90 deg
LAB6_REL = (0.60, 1.00, 0.45, 0.25, 0.50, 0.25, 0.15, 0.35, 0.20, 0.15, 0.10, 0.20, 0.10)  # approximate


def lab6_positions():
    d = LAB6_A_NM / np.sqrt(np.array(LAB6_N, float))
    return 2.0 * np.rad2deg(np.arcsin(LAM_NM / (2.0 * d)))


def lab6_pattern(instrument, rng, peak_counts=20000.0, bg_level=40.0, step=0.02, two_theta=(18.0, 89.0),
                 size_nm=2000.0, u=None):
    """LaB6 standard measured with `instrument`: sample broadening negligible (Lorentzian from a
    2 um crystallite size, no strain), flat background, Poisson counts."""
    u = fine_grid(half=3.0) if u is None else u
    x = np.arange(two_theta[0], two_theta[1] + step / 2, step)
    pos = lab6_positions()
    samples = []
    for p in pos:
        fl, _ = wh_components_deg(p, size_nm, 0.0)
        samples.append(voigt(u, fl, 0.0))
    clean = bg_level + render_peaks(x, pos, peak_counts * np.array(LAB6_REL), samples, u, instrument)
    return x, rng.poisson(clean).astype(float), pos


# ---------------------------------------------------------------------------- thin-film optics
def cauchy_n(lam_nm, a=1.92, b=0.0196, c=0.0035):
    """Cauchy index n = A + B / lambda^2 + C / lambda^4 (lambda in um). Defaults: ZnO-like
    illustrative values, n = 2.05 at 500 nm and 2.22 at 380 nm (no anomalous dispersion at the gap)."""
    l2 = (np.asarray(lam_nm, float) / 1000.0) ** 2
    return a + b / l2 + c / (l2 * l2)


def film_rt(lam_nm, n_film, d_nm, n_sub=1.52, n0=1.0):
    """Coherent film on a semi-infinite substrate, normal incidence (characteristic-matrix result).

    n_film: complex index n + i k (k > 0 absorbing). Returns (R front, T into substrate,
    R seen from the substrate side)."""
    lam = np.asarray(lam_nm, float)
    N = np.asarray(n_film, complex)
    delta = 2 * np.pi * N * d_nm / lam
    e2 = np.exp(2j * delta)
    r01, r12 = (n0 - N) / (n0 + N), (N - n_sub) / (N + n_sub)
    t01, t12 = 2 * n0 / (n0 + N), 2 * N / (N + n_sub)
    den = 1 + r01 * r12 * e2
    r = (r01 + r12 * e2) / den
    t = t01 * t12 * np.exp(1j * delta) / den
    r_back = (-r12 + (-r01) * e2) / (1 + r12 * r01 * e2)
    return np.abs(r) ** 2, (n_sub / n0) * np.abs(t) ** 2, np.abs(r_back) ** 2


def film_on_glass(lam_nm, n_film, d_nm, n_sub=1.52):
    """Total T and R of film + thick non-absorbing glass (incoherent back surface to air)."""
    rf, tf, rb_film = film_rt(lam_nm, n_film, d_nm, n_sub)
    rb = ((n_sub - 1) / (n_sub + 1)) ** 2
    den = 1 - rb_film * rb
    T = tf * (1 - rb) / den
    R = rf + tf * tf * rb / den          # transmittance is reciprocal (same both ways)
    return T, R


EDGE_TRUTH = dict(eg=3.27, eu=0.08, m=0.5, alpha_top=1.5e5, exciton=(0.25, -0.03, 0.04))


def film_alpha(E, eg, eu, m, alpha_top, exciton):
    """alpha(E) in cm^-1: Tauc-Urbach (alpha(E_max) = alpha_top) plus a Gaussian exciton (amplitude
    relative to alpha_top, offset from Eg, sigma), as in Study 5 E1."""
    E = np.asarray(E, float)
    e_max = E.max()
    c = alpha_top * e_max / (e_max - eg) ** m
    a = tauc_urbach_alpha(E, eg, eu, c, m)
    if exciton is not None:
        amp, de, sx = exciton
        a = a + amp * alpha_top * np.exp(-0.5 * ((E - (eg + de)) / sx) ** 2)
    return a


def optical_spectrum(d_nm, rng, noise_t=0.001, noise_r=0.001, wavelength_nm=(300.0, 500.0), step_nm=1.0,
                     n_sub=1.52, truth=None):
    """Measured T and R (absolute, Gaussian noise) of a film of thickness d_nm on glass."""
    tr = dict(EDGE_TRUTH, **(truth or {}))
    lam = np.arange(wavelength_nm[0], wavelength_nm[1] + step_nm / 2, step_nm)
    E = wavelength_to_energy(lam)
    alpha = film_alpha(E, tr["eg"], tr["eu"], tr["m"], tr["alpha_top"], tr["exciton"])   # cm^-1
    k = alpha * lam * 1e-7 / (4 * np.pi)
    T, R = film_on_glass(lam, cauchy_n(lam) + 1j * k, d_nm, n_sub)
    Tm = T + rng.normal(0, noise_t, lam.size)
    Rm = R + rng.normal(0, noise_r, lam.size)
    return dict(lam=lam, E=E, alpha=alpha, T=T, R=R, T_meas=Tm, R_meas=Rm, d_nm=d_nm,
                noise_t=noise_t, noise_r=noise_r, truth=tr)


def practitioner_curves(spec, t_min=0.005):
    """The two usual reductions, on points with measured T >= t_min, sorted by energy:
    (a) absorbance A = -log10 T (A <= 2.3); (b) alpha = (1/d) ln[(1 - R) / T] in cm^-1.
    Per-point standard deviations by first-order propagation of the T and R noise."""
    T, R = spec["T_meas"], spec["R_meas"]
    keep = (T >= t_min) & (R < 0.99)
    E = spec["E"][keep]
    T, R = T[keep], R[keep]
    d_cm = spec["d_nm"] * 1e-7
    A = -np.log10(T)
    sA = spec["noise_t"] / (T * np.log(10))
    al = np.log((1 - R) / T) / d_cm
    sal = np.sqrt((spec["noise_r"] / (1 - R)) ** 2 + (spec["noise_t"] / T) ** 2) / d_cm
    o = np.argsort(E)
    return dict(E=E[o], A=A[o], sA=sA[o], alpha=al[o], salpha=sal[o], n_kept=int(keep.sum()),
                n_total=int(len(spec["E"])))


__all__ = ["voigt", "pearson7", "measure_width", "voigt_components_for", "wh_components_deg", "Instrument",
           "fine_grid", "peak_on_grid", "render_peaks", "gp_draw", "realistic_background", "SCENARIOS",
           "oom_pattern", "oom_pair", "lab6_positions", "lab6_pattern", "cauchy_n", "film_rt", "film_on_glass",
           "film_alpha", "optical_spectrum", "practitioner_curves", "EDGE_TRUTH", "H_C_EV_NM"]
