"""Measured-data case studies (JAP revision): do the paper's failure modes appear on real data?

No ground truth exists, so each case uses method disagreement, bootstrap intervals and the
misfit test. Data: data/measured/ (see its README). Outputs: results/measured/case_<X>/*.csv,
results/measured/measured_summary.json and figures/measured/fig_measured_cases.png.

  A  ZnO raw-count XRD (Pretoria, sheet "XRD Er and Yb doped", column ZnO), 10-45 deg, Poisson
     deviance, Cu Ka1+Ka2 assumed: free-width fits with a quadratic vs a Chebyshev-6 background;
     single-peak Scherrer vs Williamson-Hall for assumed instrument FWHM 0 / 0.05 / 0.08 / 0.10 deg;
     parametric (Poisson) bootstrap B = 200; Monte Carlo misfit threshold from the bootstrap refits.
  A2 check of case A: the same free-width fits and single-peak fits without a Ka2 component.
  B  ZnO on ITO, processed pattern (sheet "XRD ZnO"): ITO(400)/ZnO(101) pair fitted alone and inside
     the whole pattern (29-66 deg, 14 reflections), Gaussian chi2 with the noise SD of a flat region;
     distinct multi-start solutions within delta chi2 <= 1; with and without a Ka2 component
     (the processed data may be Ka2-stripped).
  C  ZnO UV-Vis (sheet "UV-Vis ZnO"): 348-349 nm step masked; joint Tauc-Urbach (m = 1/2) with and
     without the exciton term, tangents T1-T3; wild bootstrap B = 200; BIC (unknown variance).
  D  InAlN UV-Vis, 12 films (Mendeley): A > 4 and lambda < 297 nm cut; joint fit m = 1/2 and m = 2,
     BIC choice, T1-T3 (m = 1/2); wild bootstrap B = 200 of the BIC-chosen joint fit.
  E  InAlN XRD, 12 films: Scherrer size of the broad (002) with a quadratic vs Chebyshev-6 background.

Seeds: independent data / optimizer streams per (case, replicate) (measured_tools.replicate_seeds).
Usage: python examples/measured_cases.py [--only A,A2,B,C,D,E] [--boot 200] [--out results/measured]
       [--figures figures/measured] [--quick]   (--quick: small budgets and B, for tests only)
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import pilot  # noqa: E402,F401  (one BLAS thread per worker, N_PROCS)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from multiprocessing import Pool  # noqa: E402

import measured_tools as T  # noqa: E402
from thinfit.xrd import XRDModel  # noqa: E402
from thinfit.scherrer import window_model, scherrer_size  # noqa: E402
from thinfit.absorption import (AbsorptionEdgeModel, wavelength_to_energy, classic_tauc,  # noqa: E402
                                classic_urbach, tauc_fixed_range, tauc_segmented)

CASE_ID = {"A": 1, "B": 2, "C": 3, "D": 4, "E": 5}
ORIG = 10 ** 6  # replicate index of the fit to the measured data itself
Q = {"budget_xrd": 30000, "budget_boot": 10000, "budget_edge": 8000, "budget_edge_boot": 3000,
     "starts_pair": 300, "starts_whole": 60, "nfev_whole": 15000, "budget_e": 15000}
QUICK = {"budget_xrd": 2000, "budget_boot": 600, "budget_edge": 800, "budget_edge_boot": 300,
         "starts_pair": 12, "starts_whole": 3, "nfev_whole": 800, "budget_e": 1500}

# ------------------------------------------------------------------ case A
A_WIN = [(31.4, 32.2), (34.1, 34.9), (35.9, 36.7)]
A_LAB = ["(100)", "(002)", "(101)"]
A_INST = (0.0, 0.05, 0.08, 0.10)
A_RANGE = (10.0, 45.0)


def data_a(xr=A_RANGE):
    x, y = T.load_up_sheet("XRD Er and Yb doped", 0, 1)
    s = (x >= xr[0]) & (x <= xr[1])
    return x[s], y[s]


def model_a(width, bg, inst=0.0, y=None, xr=A_RANGE, ka2=True):
    x, y0 = data_a(xr)
    return XRDModel(x, y0 if y is None else y, A_WIN, width_model=width, bg_order=bg, labels=A_LAB,
                    objective_type="deviance", instrument=(0.0, 0.0, inst ** 2) if inst > 0 else None,
                    with_ka2=ka2)


def _summ_a(model, xb):
    pk = model.peak_params(xb)
    out = {f"fwhm_{lab}": float(pk[i, 2]) for i, lab in enumerate(A_LAB)}
    out.update({f"pos_{lab}": float(pk[i, 0]) for i, lab in enumerate(A_LAB)})
    if model.width_model == "wh":
        d, eps, eta = model.phase_params(xb)[0]
        out.update(D_nm=float(d), eps=float(eps), eta=float(eta))
    out["dev_dof"] = float(model.reduced_chi2(xb))
    return out


def boot_a(job):
    """One parametric-bootstrap replicate: Poisson data from the best fit, refit."""
    (width, bg, inst), xbest, b, budget = job
    m0 = model_a(width, bg, inst)
    ds, os_ = T.replicate_seeds(CASE_ID["A"], b)
    yb = T.poisson_resample(m0.simulate(xbest), ds)
    mb = model_a(width, bg, inst, y=yb)
    r = T.fit_ms(mb, budget, os_, x_start=xbest)
    return dict(width=width, bg=bg, inst=inst, b=b, **_summ_a(mb, r.x))


# ------------------------------------------------------------------ case B
B_PEAKS = [30.63, 31.80, 34.48, 35.52, 36.28, 37.75, 41.88, 45.72, 47.57, 51.06, 56.61, 59.19, 60.71, 62.88]
B_LAB = ["ITO(222)", "ZnO(100)", "ZnO(002)", "ITO(400)", "ZnO(101)", "ITO(411)", "ITO(332)", "ITO(431)",
         "ZnO(102)", "ITO(440)", "ZnO(110)", "ITO?(59.2)", "ITO(622)", "ZnO(103)"]
B_PAIR = ("ITO(400)", "ZnO(101)")
B_FLAT = (52.5, 55.5)
B_WHOLE = (29.0, 66.0)
B_ALONE = (35.0, 36.9)


def data_b():
    return T.load_up_sheet("XRD ZnO", 0, 1)


def sigma_b():
    x, y = data_b()
    return T.flat_region_sigma(x, y, *B_FLAT, order=2)


def model_b(kind, ka2=True):
    x, y = data_b()
    if kind == "alone":
        s = (x >= B_ALONE[0]) & (x <= B_ALONE[1])
        idx = [B_LAB.index(lab) for lab in B_PAIR]
        m = XRDModel(x[s], y[s], [(B_PEAKS[i] - 0.3, B_PEAKS[i] + 0.3) for i in idx], width_model="free",
                     bg_order=1, labels=list(B_PAIR), with_ka2=ka2, objective_type="neyman")
    else:
        s = (x >= B_WHOLE[0]) & (x <= B_WHOLE[1])
        m = XRDModel(x[s], y[s], [(p - 0.3, p + 0.3) for p in B_PEAKS], width_model="free", bg_order=6,
                     labels=list(B_LAB), with_ka2=ka2, objective_type="neyman")
    m.sigma = np.full(len(m.y), sigma_b())  # Gaussian chi2 with the flat-region noise SD
    return m


def ms_b(job):
    kind, ka2, start, nfev = job
    m = model_b(kind, ka2)
    _, os_ = T.replicate_seeds(CASE_ID["B"], start)
    F, U, X = T.multistart_solutions(m, 1, os_, max_nfev=nfev)
    pk = m.peak_params(X[0])
    out = dict(kind=kind, ka2=ka2, start=start, chi2=float(F[0]))
    for lab in B_PAIR:
        i = m.labels.index(lab)
        out[f"fwhm_{lab}"], out[f"pos_{lab}"], out[f"h_{lab}"] = float(pk[i, 2]), float(pk[i, 0]), float(pk[i, 1])
        out[f"eta_{lab}"] = float(pk[i, 3])
    out["u"] = list(map(float, U[0]))
    return out


# ------------------------------------------------------------------ edges (cases C, D)
C_MASK_NM = (348.0, 349.0)
C_RANGES = {"main": (2.90, 3.90), "below_step": (2.90, 3.54)}
D_FILES = {"sccm_12.5": "sccm 12.5.xlsx", "sccm_17.5": "sccm 17.5.xlsx", "sccm_22.5": "sccm 22.5.xlsx",
           "1_a_2": "1 a 2.xlsx", "2_a_1": "2 a 1.xlsx", "3_a_1": "3 a 1.xlsx", "9mT_20W": "9mT_20W.xlsx",
           "9mT_30W": "9mT_30W.xlsx", "9mT_40W": "9mT_40W.xlsx", "3mT_20W": "3mT_ 20W.xlsx",
           "3mT_40W": "3mT_40W.xlsx", "3mT_50W": "3mT_50W.xlsx"}
D_EU_BOUNDS = (0.005, 1.5)  # sub-gap absorption of these films is far broader than a usual Urbach tail


def data_c(rng_name="main"):
    lam, A = T.load_up_sheet("UV-Vis ZnO", 0, 1)
    keep = ~((lam >= C_MASK_NM[0]) & (lam <= C_MASK_NM[1]))
    E = wavelength_to_energy(lam)
    lo, hi = C_RANGES[rng_name]
    s = keep & (E >= lo) & (E <= hi)
    return E[s], A[s]


def data_d(name, thickness_nm):
    lam, A = T.load_inaln_uvvis(D_FILES[name])
    keep = (A <= 4.0) & (lam >= 297.0)
    E = wavelength_to_energy(lam[keep])
    lo, hi = T.edge_window(E, A[keep])
    s = (E >= lo) & (E <= hi)
    return E[s], T.alpha_from_absorbance(A[keep][s], thickness_nm), (lo, hi)


def edge_model(E, y, m=0.5, exciton=False, eu_bounds=(0.005, 0.5)):
    return AbsorptionEdgeModel(E, y, m=m, exciton=exciton, eu_bounds=eu_bounds)


def edge_stats(model, x):
    r = model.simulate(x) - model.y
    rss = float(r @ r)
    n, k = len(model.y), model.dim
    return dict(Eg=float(x[0]), Eu=float(x[1]), rss=rss, n=n, k=k, bic=T.bic_gaussian(rss, n, k),
                sigma=float(model.sigma), chi2_red=float(model.reduced_chi2(x)),
                eu_at_bound=bool(np.isclose(x[1], model.upper[1]) or np.isclose(x[1], model.lower[1])))


def tangents(E, y, m=0.5):
    t1 = classic_tauc(E, y, m=m)
    t2, _ = tauc_fixed_range(E, y, m=m)
    t3, _ = tauc_segmented(E, y, m=m)
    yy = y - min(y.min(), 0) + 1e-12
    return dict(T1=float(t1), T2=float(t2), T3=float(t3),
                Eu_T1=float(classic_urbach(E, yy, t1)) if np.isfinite(t1) else np.nan)


def boot_edge(job):
    """Wild-bootstrap replicate of a joint edge fit."""
    case, key, E, y, m, exciton, eu_bounds, xbest, b, budget = job
    m0 = edge_model(E, y, m, exciton, eu_bounds)
    fit = m0.simulate(xbest)
    ds, os_ = T.replicate_seeds(CASE_ID[case], b + 1000 * key)
    yb = T.wild_resample(fit, m0.y - fit, ds)
    mb = edge_model(m0.E, yb, m, exciton, eu_bounds)
    mb.sigma = m0.sigma
    r = T.fit_ms(mb, budget, os_, x_start=xbest)
    return dict(key=key, b=b, Eg=float(r.x[0]), Eu=float(r.x[1]))


# ------------------------------------------------------------------ case E
E_RANGE = (20.0, 50.0)


def model_e(name, bg):
    x, y = T.load_inaln_xy(name)
    s = (x >= E_RANGE[0]) & (x <= E_RANGE[1])
    return XRDModel(x[s], y[s], [(31.0, 34.0)], width_model="free", bg_order=bg, labels=["(002)"],
                    fwhm_bounds=(0.02, 12.0), objective_type="deviance")


def fit_e(job):
    name, bg, budget = job
    m = model_e(name, bg)
    r = T.fit_ms(m, budget, T.replicate_seeds(CASE_ID["E"], ORIG + bg)[1])
    x0, h, w, eta = m.peak_params(r.x)[0]
    return dict(file=name, bg=bg, pos=float(x0), fwhm_deg=float(w), eta=float(eta), height=float(h),
                D_nm=scherrer_size(x0, w), dev_dof=float(m.reduced_chi2(r.x)),
                fwhm_at_bound=bool(w > 11.9 or w < 0.03))


# ------------------------------------------------------------------ runners
def run_a(pool, q, B, out):
    t0 = time.time()
    best, rows = {}, []
    specs = [("free", 2, 0.0), ("free", 6, 0.0)] + [("wh", bg, i) for bg in (2, 6) for i in A_INST]
    for spec in specs:
        m = model_a(*spec)
        r = T.fit_ms(m, q["budget_xrd"], T.replicate_seeds(CASE_ID["A"], ORIG)[1])
        best[spec] = r.x
        rows.append(dict(width=spec[0], bg=spec[1], inst=spec[2], dim=m.dim, n=len(m.y), **_summ_a(m, r.x)))
    for bg in (2, 6):  # narrower range, as a check of the range effect
        m = model_a("free", bg, xr=(28.0, 40.0))
        r = T.fit_ms(m, q["budget_xrd"], T.replicate_seeds(CASE_ID["A"], ORIG)[1])
        rows.append(dict(width="free", bg=bg, inst=0.0, range="28-40", dim=m.dim, n=len(m.y), **_summ_a(m, r.x)))
    fits = pd.DataFrame(rows)
    fits["range"] = fits["range"].fillna("10-45") if "range" in fits else "10-45"
    # single-peak Scherrer (one window per reflection, linear background)
    x, y = data_a()
    sp = []
    pos = fits[(fits.width == "free") & (fits.bg == 6) & (fits.range == "10-45")].iloc[0]
    for lab in A_LAB:
        c = float(pos[f"pos_{lab}"])
        m = window_model(x, y, [(c - 0.3, c + 0.3)], center=c, half_window=0.8, bg_order=1, labels=[lab])
        r = T.fit_ms(m, q["budget_xrd"] // 3, T.replicate_seeds(CASE_ID["A"], ORIG)[1])
        x0, h, w, eta = m.peak_params(r.x)[0]
        for inst in A_INST:
            sp.append(dict(method="single-peak Scherrer", peak=lab, inst=inst, fwhm=float(w),
                           D_nm=scherrer_size(x0, w, inst), dev_dof=float(m.reduced_chi2(r.x))))
        for bg in (2, 6):  # Scherrer from the whole-pattern free fits
            f = fits[(fits.width == "free") & (fits.bg == bg) & (fits.range == "10-45")].iloc[0]
            for inst in A_INST:
                sp.append(dict(method=f"whole-pattern Scherrer, bg {bg}", peak=lab, inst=inst,
                               fwhm=float(f[f"fwhm_{lab}"]),
                               D_nm=scherrer_size(float(f[f"pos_{lab}"]), float(f[f"fwhm_{lab}"]), inst)))
    sizes = pd.DataFrame(sp)
    # bootstrap
    bspecs = [("free", 2, 0.0), ("free", 6, 0.0), ("wh", 6, 0.0), ("wh", 6, 0.08)]
    jobs = [(s, best[s], b, q["budget_boot"]) for s in bspecs for b in range(B)]
    boot = pd.DataFrame(pool.map(boot_a, jobs, chunksize=1))
    os.makedirs(out, exist_ok=True)
    fits.to_csv(os.path.join(out, "fits.csv"), index=False, lineterminator="\n")
    sizes.to_csv(os.path.join(out, "sizes.csv"), index=False, lineterminator="\n")
    boot.to_csv(os.path.join(out, "bootstrap.csv"), index=False, lineterminator="\n")
    np.save(os.path.join(out, "best_free_bg2.npy"), best[("free", 2, 0.0)])
    np.save(os.path.join(out, "best_free_bg6.npy"), best[("free", 6, 0.0)])
    print(f"case A done in {time.time() - t0:.0f} s", flush=True)


def run_a_ka2(pool, q, out):
    """Case A check: the same fits without a Ka2 component (the wavelength set-up is not stated)."""
    t0 = time.time()
    rows = []
    x, y = data_a()
    for bg in (2, 6):
        for ka2 in (True, False):
            m = model_a("free", bg, ka2=ka2)
            r = T.fit_ms(m, q["budget_xrd"], T.replicate_seeds(CASE_ID["A"], ORIG)[1])
            rows.append(dict(fit=f"whole scan, bg {bg}", ka2=ka2, **_summ_a(m, r.x)))
    for lab, (lo, hi) in zip(A_LAB, A_WIN):
        c = 0.5 * (lo + hi)
        for ka2 in (True, False):
            m = window_model(x, y, [(lo, hi)], center=c, half_window=0.8, bg_order=1, labels=[lab])
            m.with_ka2 = ka2
            r = T.fit_ms(m, q["budget_xrd"] // 3, T.replicate_seeds(CASE_ID["A"], ORIG)[1])
            x0, h, w, eta = m.peak_params(r.x)[0]
            rows.append(dict(fit=f"single peak {lab}", ka2=ka2, **{f"fwhm_{lab}": float(w), f"pos_{lab}": float(x0)},
                             D_scherrer_nm=scherrer_size(x0, w), dev_dof=float(m.reduced_chi2(r.x))))
    os.makedirs(out, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, "ka2_check.csv"), index=False, lineterminator="\n")
    print(f"case A Ka2 check done in {time.time() - t0:.0f} s", flush=True)


def run_b(pool, q, out):
    t0 = time.time()
    jobs = [("alone", True, s, 3000) for s in range(q["starts_pair"])]
    jobs += [("alone", False, s, 3000) for s in range(q["starts_pair"])]
    jobs += [("whole", ka2, 10000 + s, q["nfev_whole"]) for ka2 in (True, False) for s in range(q["starts_whole"])]
    res = pd.DataFrame(pool.map(ms_b, jobs, chunksize=1))
    os.makedirs(out, exist_ok=True)
    res.drop(columns="u").to_csv(os.path.join(out, "multistart.csv"), index=False, lineterminator="\n")
    summ = []
    for (kind, ka2), g in res.groupby(["kind", "ka2"]):
        g = g.reset_index(drop=True)
        keep = T.distinct_solutions(g.chi2.values, np.array(g.u.tolist()), delta=1.0, tol=1e-3)
        near = g.loc[keep]
        best = g.loc[g.chi2.idxmin()]
        m = model_b(kind, ka2)
        rec = dict(kind=kind, ka2=ka2, n_points=len(m.y), dim=m.dim, sigma=float(m.sigma[0]), starts=len(g),
                   chi2_min=float(best.chi2), chi2_dof=float(best.chi2) / (len(m.y) - m.dim),
                   n_within_1=int((g.chi2 <= g.chi2.min() + 1).sum()), n_distinct_within_1=len(keep))
        for lab in B_PAIR:
            rec[f"fwhm_{lab}"] = float(best[f"fwhm_{lab}"])
            rec[f"pos_{lab}"] = float(best[f"pos_{lab}"])
            rec[f"fwhm_{lab}_min_within_1"] = float(near[f"fwhm_{lab}"].min())
            rec[f"fwhm_{lab}_max_within_1"] = float(near[f"fwhm_{lab}"].max())
        summ.append(rec)
    pd.DataFrame(summ).to_csv(os.path.join(out, "summary.csv"), index=False, lineterminator="\n")
    print(f"case B done in {time.time() - t0:.0f} s", flush=True)


def run_c(pool, q, B, out):
    t0 = time.time()
    rows, jobs, best = [], [], {}
    for rname in C_RANGES:
        E, A = data_c(rname)
        for k, exc in enumerate((False, True)):
            m = edge_model(E, A, 0.5, exc)
            r = T.fit_ms(m, q["budget_edge"], T.replicate_seeds(CASE_ID["C"], ORIG + k)[1])
            key = len(rows)
            best[key] = (m, r.x)
            st = edge_stats(m, r.x)
            extra = dict(E_x=float(r.x[5]), s_x=float(r.x[6]), A_x=float(r.x[4])) if exc else {}
            rows.append(dict(key=key, range=rname, method="joint + exciton" if exc else "joint", **st, **extra))
            if rname == "main":
                jobs += [("C", key, m.E, m.y, 0.5, exc, (0.005, 0.5), r.x, b, q["budget_edge_boot"]) for b in range(B)]
        tg = tangents(E, A)
        for t in ("T1", "T2", "T3"):
            rows.append(dict(range=rname, method=t, Eg=tg[t], Eu=tg["Eu_T1"] if t == "T1" else np.nan))
    boot = pd.DataFrame(pool.map(boot_edge, jobs, chunksize=4))
    tab = pd.DataFrame(rows)
    for key, g in boot.groupby("key"):
        i = tab.index[tab.key == key][0]
        tab.loc[i, ["Eg_lo", "Eg_hi"]] = T.interval95(g.Eg)
        tab.loc[i, ["Eu_lo", "Eu_hi"]] = T.interval95(g.Eu)
    os.makedirs(out, exist_ok=True)
    tab.to_csv(os.path.join(out, "edge.csv"), index=False, lineterminator="\n")
    boot.to_csv(os.path.join(out, "bootstrap.csv"), index=False, lineterminator="\n")
    for key, (m, x) in best.items():
        np.save(os.path.join(out, f"best_{key}.npy"), x)
    print(f"case C done in {time.time() - t0:.0f} s", flush=True)


def run_d(pool, q, B, out):
    t0 = time.time()
    P = T.load_inaln_parameters()
    rows, jobs = [], []
    for j, r in P.iterrows():
        name = r.XRD_file.split(".raw")[0].strip()
        E, y, (lo, hi) = data_d(name, r.Thickness_nm)
        fits = {}
        for k, mexp in enumerate((0.5, 2.0)):
            m = edge_model(E, y, mexp, False, D_EU_BOUNDS)
            res = T.fit_ms(m, q["budget_edge"], T.replicate_seeds(CASE_ID["D"], ORIG + 10 * j + k)[1])
            fits[mexp] = (m, res.x, edge_stats(m, res.x))
        choice = min(fits, key=lambda mm: fits[mm][2]["bic"])
        tg = tangents(E, y, 0.5)
        rec = dict(sample=r.Sample, file=name, thickness_nm=r.Thickness_nm, e_lo=lo, e_hi=hi, n=len(E),
                   Eg_pub=r.Eg_eV, window_pub=r.Tauc_fit_window_eV, DeltaE_pub=r.DeltaE_eV, m_bic=choice,
                   dBIC_m2_minus_mhalf=fits[2.0][2]["bic"] - fits[0.5][2]["bic"], **tg)
        for mexp, (_, x, st) in fits.items():
            tag = "half" if mexp == 0.5 else "2"
            rec.update({f"Eg_m{tag}": st["Eg"], f"Eu_m{tag}": st["Eu"], f"Eu_at_bound_m{tag}": st["eu_at_bound"],
                        f"chi2_red_m{tag}": st["chi2_red"], "sigma_robust": st["sigma"]})
        rows.append(rec)
        m, x, _ = fits[choice]
        jobs += [("D", j, m.E, m.y, choice, False, D_EU_BOUNDS, x, b, q["budget_edge_boot"]) for b in range(B)]
    boot = pd.DataFrame(pool.map(boot_edge, jobs, chunksize=4))
    tab = pd.DataFrame(rows)
    for j, g in boot.groupby("key"):
        tab.loc[j, ["Eg_boot_lo", "Eg_boot_hi"]] = T.interval95(g.Eg)
        tab.loc[j, ["Eu_boot_lo", "Eu_boot_hi"]] = T.interval95(g.Eu)
    tab["tangent_spread"] = tab[["T1", "T2", "T3"]].max(axis=1) - tab[["T1", "T2", "T3"]].min(axis=1)
    tab["boot_width"] = tab.Eg_boot_hi - tab.Eg_boot_lo
    os.makedirs(out, exist_ok=True)
    tab.to_csv(os.path.join(out, "films.csv"), index=False, lineterminator="\n")
    boot.to_csv(os.path.join(out, "bootstrap.csv"), index=False, lineterminator="\n")
    print(f"case D done in {time.time() - t0:.0f} s", flush=True)


def run_e(pool, q, out):
    t0 = time.time()
    P = T.load_inaln_parameters()
    names = [f.split(".raw")[0].strip() for f in P.XRD_file]
    res = pd.DataFrame(pool.map(fit_e, [(n, bg, q["budget_e"]) for n in names for bg in (2, 6)], chunksize=1))
    pub = P.assign(file=names)[["Sample", "file", "2theta_002_deg", "FWHM_rad", "D_nm"]].rename(
        columns={"D_nm": "D_pub_nm", "2theta_002_deg": "pos_pub"})
    res = res.merge(pub, on="file")
    os.makedirs(out, exist_ok=True)
    res.to_csv(os.path.join(out, "scherrer.csv"), index=False, lineterminator="\n")
    print(f"case E done in {time.time() - t0:.0f} s", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", default="A,A2,B,C,D,E")
    ap.add_argument("--boot", type=int, default=200)
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "measured"))
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    q = QUICK if a.quick else Q
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    with Pool(pilot.N_PROCS) as pool:
        for c in [s.strip() for s in a.only.split(",") if s.strip()]:
            d = os.path.join(a.out, f"case_{c}")
            d = os.path.join(a.out, "case_A") if c == "A2" else d
            {"A": lambda: run_a(pool, q, a.boot, d), "A2": lambda: run_a_ka2(pool, q, d), "B": lambda: run_b(pool, q, d),
             "C": lambda: run_c(pool, q, a.boot, d), "D": lambda: run_d(pool, q, a.boot, d),
             "E": lambda: run_e(pool, q, d)}[c]()
    path = os.path.join(a.out, "run_info.json")
    runs = []
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            runs = json.load(fh).get("runs", [])
    runs.append(dict(cases=a.only, boot=a.boot, quick=a.quick, budgets=q, workers=pilot.N_PROCS,
                     seconds=round(time.time() - t0, 1), independent_streams=True,
                     finished=time.strftime("%Y-%m-%d %H:%M:%S")))
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"runs": runs}, fh, indent=2)
    print(f"ALL DONE in {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
