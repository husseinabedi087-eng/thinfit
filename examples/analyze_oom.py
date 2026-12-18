"""Analysis of the step 7 out-of-model runs (examples/oom_runs.py).

Reads <src>/{lab6,pair_thr,optics,pair,pattern}.jsonl.gz and the in-model revision results
(results/revision/study{1,2_30k,4,5}.csv, thresholds.json). Writes CSV tables to <src>/analysis/,
fills the <!-- BEGIN name --> ... <!-- END name --> blocks of <src>/OOM_REPORT.md (if it exists) and
draws figures/revision/fig_oom.png.

Convention references (no fitting): the paper's linear WH relation, beta cos(theta) = K lambda / D +
4 eps sin(theta), fitted by ordinary least squares per phase to the EXACT numerical FWHM (or integral
breadth) of every true sample profile of a dataset. The datasets are regenerated from the same streams
as the runs (checked against the stored true widths). Variants: integral breadth with the same K,
the quadratic (Gaussian-Gaussian) form, and the Halder-Wagner form for Lorentzian size + Gaussian
strain (on FWHM, and on integral breadth with the Lorentz/Gauss breadth constants).

Usage: python examples/analyze_oom.py [--src results/revision/oom] [--figures figures/revision]
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import chi2 as chi2_dist  # noqa: E402

import details_io  # noqa: E402
import uncertainty_tools as U  # noqa: E402
from analyze_hp import fill_report  # noqa: E402
from thinfit import oom  # noqa: E402
from thinfit.profiles import CU_KA1  # noqa: E402

REV = os.path.join(ROOT, "results", "revision")
LAM_NM = CU_KA1 / 10.0
K = 0.9
PHASES = ("ZnO", "PbS")
TRUE_D, TRUE_EPS = (60.0, 30.0), (1.0e-3, 2.0e-3)
SIZE_BOUNDS, STRAIN_BOUNDS = (3.0, 500.0), (0.0, 0.01)
SEPS = (0.5, 1.0, 2.0)
THICK = (200.0, 500.0, 1000.0)
GENERATOR = {"V voigt": "Voigt", "P pearson7": "Pearson VII", "I instrument": "Voigt", "B background": "pseudo-Voigt",
             "A all": "Voigt"}
SCEN_LABEL = {"V voigt": "V: Voigt sample", "P pearson7": "P: Pearson VII sample", "I instrument": "I: Voigt ⊗ instrument",
              "B background": "B: glass halo + GP background", "A all": "A: all (V + I + B)"}


def load(src, part):
    p = os.path.join(src, f"{part}.jsonl.gz")
    return details_io.load_details(p)[0] if os.path.exists(p) else []


def frac(k, n):
    if not n:
        return "–"
    lo, hi = U.wilson(k, n)
    return f"{k}/{n} [{max(0.0, 100 * lo):.0f}–{min(100.0, 100 * hi):.0f} %]"


def med_iqr(v, scale=100.0, fmt="{:+.1f}"):
    v = np.asarray(v, float) * scale
    v = v[np.isfinite(v)]
    if not len(v):
        return "–"
    q1, q2, q3 = np.percentile(v, [25, 50, 75])
    return f"{fmt.format(q2)} [{fmt.format(q1)}, {fmt.format(q3)}]"


def thresholds():
    with open(os.path.join(REV, "thresholds.json"), encoding="utf-8") as fh:
        return json.load(fh)


# ------------------------------------------------------------------ WH conventions on exact widths
def wh_conventions(pos, fwhm, ib):
    """Size (nm) and strain from exact widths of one phase, without fitting a profile.

    Returns {variant: (D, eps)}. pos, widths in deg 2-theta."""
    th = np.deg2rad(np.asarray(pos, float)) / 2.0
    s, c = np.sin(th), np.cos(th)
    out = {}
    for name, w in (("FWHM", fwhm), ("IB", ib)):
        y = np.deg2rad(np.asarray(w, float)) * c
        b, a = np.polyfit(4 * s, y, 1)                                  # linear WH (the paper's)
        out[f"linear {name}"] = (K * LAM_NM / a if a > 0 else np.nan, b)
    y = np.deg2rad(np.asarray(fwhm, float)) * c
    B, A = np.polyfit((4 * s) ** 2, y ** 2, 1)                          # quadratic: Gauss size + Gauss strain
    out["quadratic FWHM"] = (K * LAM_NM / np.sqrt(A) if A > 0 else np.nan, np.sqrt(B) if B > 0 else np.nan)
    for name, w, cl, cg in (("FWHM", fwhm, 1.0, 1.0), ("IB", ib, np.pi / 2, np.sqrt(np.pi / (4 * np.log(2))))):
        y = np.deg2rad(np.asarray(w, float)) * c
        X = np.column_stack([y, (4 * s) ** 2])                          # y^2 = (cl K lam / D) y + (cg eps 4 sin)^2
        c1, c2 = np.linalg.lstsq(X, y * y, rcond=None)[0]
        out[f"Halder-Wagner {name}"] = (cl * K * LAM_NM / c1 if c1 > 0 else np.nan,
                                        np.sqrt(c2) / cg if c2 > 0 else np.nan)
    return out


VARIANTS = ["linear FWHM", "linear IB", "quadratic FWHM", "Halder-Wagner FWHM", "Halder-Wagner IB"]


def regenerate(scenario, seed):
    import oom_runs as R
    si = R.SCEN.index(scenario)
    return oom.oom_pattern(scenario, R._rng(R.CODE["pattern_data"], si, seed), instrument=R.INSTRUMENT)


def convention_table(seeds, pattern_recs):
    """Per scenario and seed: the convention (D, eps) of every variant for both phases."""
    stored = {(r["scenario"], r["seed"]): r for r in pattern_recs}
    rows, mism = [], 0
    for scen in GENERATOR:
        for k in seeds:
            d = regenerate(scen, k)
            r = stored.get((scen, k))
            if r is not None:
                i = d["labels"].index("PbS(400)")
                mism += int(abs(d["true_fwhm_sample"][i] - r["PbS(400)_fwhm_true"]) > 1e-12)
            for p, name in enumerate(PHASES):
                sel = d["phases"] == p
                conv = wh_conventions(d["true_pos"][sel], d["true_fwhm_sample"][sel], d["true_ib_sample"][sel])
                row = dict(scenario=scen, seed=k, phase=name, m7=float(d["m7"][p]))
                for v, (D, e) in conv.items():
                    row[f"{v}:D"], row[f"{v}:eps"] = D, e
                # width the linear-FWHM convention line implies at PbS(400) / ZnO(103)
                for lab in ("PbS(400)", "ZnO(103)"):
                    i = d["labels"].index(lab)
                    if d["phases"][i] == p:
                        D, e = conv["linear FWHM"]
                        th = np.deg2rad(d["true_pos"][i]) / 2
                        row[f"{lab}_w_conv"] = float(np.rad2deg((K * LAM_NM / D + 4 * e * np.sin(th)) / np.cos(th)))
                        row[f"{lab}_w_true"] = float(d["true_fwhm_sample"][i])
                rows.append(row)
    return pd.DataFrame(rows), mism


# ------------------------------------------------------------------ whole pattern
def best_pattern(recs):
    d = pd.DataFrame(recs)
    if d.empty:
        return d, d
    both = d.pivot_table(index=["scenario", "fit_type", "seed"], columns="method", values="dev").reset_index()
    best = d.loc[d.groupby(["scenario", "fit_type", "seed"]).dev.idxmin()].reset_index(drop=True)
    return best, both


def at_bound(d):
    hit = pd.Series(False, index=d.index)
    for p in PHASES:
        v = d[f"{p}_D"]
        hit |= (v >= SIZE_BOUNDS[1] * (1 - 1e-6)) | (v <= SIZE_BOUNDS[0] * (1 + 1e-6))
        v = d[f"{p}_eps"]
        hit |= (v >= STRAIN_BOUNDS[1] * (1 - 1e-6)) | (v <= STRAIN_BOUNDS[0] + 1e-12)
    return hit


FIT_ORDER = [("V voigt", "naive"), ("P pearson7", "naive"), ("I instrument", "naive"), ("I instrument", "remedy"),
             ("B background", "naive"), ("B background", "remedy"), ("A all", "naive"), ("A all", "remedy")]
REMEDY = {"I instrument": "Caglioti from LaB6", "B background": "Chebyshev order 6",
          "A all": "order 6 + Caglioti from LaB6"}


def ft_label(scen, ft):
    return f"{SCEN_LABEL[scen]}, {'naive' if ft == 'naive' else 'remedy: ' + REMEDY[scen]}"


def pattern_tables(best, both, conv, thr4):
    t = {}
    lines = ["| data | fit | ZnO D | ZnO ε | PbS D | PbS ε | PbS(400) FWHM | ZnO(103) FWHM | deviance/dof, median | "
             "flagged (> {:.4f}) | D or ε at a bound |".format(thr4), "|---|---|---|---|---|---|---|---|---|---|---|"]
    rows = []
    for scen, ft in FIT_ORDER:
        g = best[(best.scenario == scen) & (best.fit_type == ft)]
        if g.empty:
            continue
        fl, ab = (g.dev_red > thr4), at_bound(g)
        lines.append(f"| {SCEN_LABEL[scen]} | {'naive' if ft == 'naive' else 'remedy: ' + REMEDY[scen]} | "
                     + " | ".join(med_iqr(g[c]) for c in ("ZnO_D_rel_err", "ZnO_eps_rel_err", "PbS_D_rel_err",
                                                           "PbS_eps_rel_err", "PbS(400)_fwhm_rel_err", "ZnO(103)_fwhm_rel_err"))
                     + f" | {g.dev_red.median():.3f} | {frac(int(fl.sum()), len(g))} | {frac(int(ab.sum()), len(g))} |")
        rows.append(dict(scenario=scen, fit_type=ft, n=len(g), flagged=int(fl.sum()), at_bound=int(ab.sum()),
                         **{f"{c}_median": g[c].median() for c in ("ZnO_D_rel_err", "ZnO_eps_rel_err", "PbS_D_rel_err",
                                                                    "PbS_eps_rel_err", "PbS(400)_fwhm_rel_err",
                                                                    "ZnO(103)_fwhm_rel_err", "dev_red")}))
    t["P_errors"] = "\n".join(lines)
    # optimizer agreement
    if {"MS-TRF", "CMA-ES+TRF"} <= set(both.columns):
        lines = ["| data | fit | both methods within Δ ≤ 1 | MS-TRF better by > 1 | CMA-ES+TRF better by > 1 |",
                 "|---|---|---|---|---|"]
        for scen, ft in FIT_ORDER:
            g = both[(both.scenario == scen) & (both.fit_type == ft)].dropna(subset=["MS-TRF", "CMA-ES+TRF"])
            if g.empty:
                continue
            dd = g["MS-TRF"] - g["CMA-ES+TRF"]
            lines.append(f"| {SCEN_LABEL[scen]} | {ft} | {int((dd.abs() <= 1).sum())}/{len(g)} | "
                         f"{int((dd < -1).sum())}/{len(g)} | {int((dd > 1).sum())}/{len(g)} |")
        t["P_methods"] = "\n".join(lines)
    # decomposition: total = convention + fitting (relative to the truth)
    lines = ["| data | fit | quantity | total error | convention bias (linear-FWHM WH on exact widths) | fitting bias "
             "(fit − convention) |", "|---|---|---|---|---|---|"]
    dec = []
    for scen, ft in FIT_ORDER:
        g = best[(best.scenario == scen) & (best.fit_type == ft)]
        if g.empty:
            continue
        for p, name in enumerate(PHASES):
            c = conv[(conv.scenario == scen) & (conv.phase == name)].set_index("seed")
            gg = g.set_index("seed")
            for q, true in (("D", TRUE_D[p]), ("eps", TRUE_EPS[p])):
                fit = gg[f"{name}_{q}"]
                cv = c[f"linear FWHM:{q}"].reindex(fit.index)
                tot, cb, fb = fit / true - 1, cv / true - 1, (fit - cv) / true
                dec.append(dict(scenario=scen, fit_type=ft, phase=name, quantity=q, total=tot.median(),
                                convention=cb.median(), fitting=fb.median()))
                lines.append(f"| {SCEN_LABEL[scen]} | {ft} | {name} {'D' if q == 'D' else 'ε'} | {med_iqr(tot)} | "
                             f"{med_iqr(cb)} | {med_iqr(fb)} |")
        for lab in ("PbS(400)", "ZnO(103)"):
            col = f"{lab}_w_conv"
            c = conv[(conv.scenario == scen) & conv[col].notna()].set_index("seed")
            gg = g.set_index("seed")
            wt = c[f"{lab}_w_true"].reindex(gg.index)
            wc = c[col].reindex(gg.index)
            wf = gg[f"{lab}_fwhm_fit"]
            lines.append(f"| {SCEN_LABEL[scen]} | {ft} | {lab} FWHM | {med_iqr(wf / wt - 1)} | {med_iqr(wc / wt - 1)} | "
                         f"{med_iqr((wf - wc) / wt)} |")
    t["P_decomposition"] = "\n".join(lines)
    return t, pd.DataFrame(rows), pd.DataFrame(dec)


def variant_table(conv):
    """Convention bias of each WH variant per generator (median over seeds)."""
    lines = ["| generator (scenarios) | quantity | " + " | ".join(VARIANTS) + " |", "|---|---|" + "---|" * len(VARIANTS)]
    seen = set()
    rows = []
    for scen, gen in GENERATOR.items():
        if gen in seen:
            continue
        seen.add(gen)
        scen_list = [s for s, g in GENERATOR.items() if g == gen]
        c = conv[conv.scenario == scen]
        for p, name in enumerate(PHASES):
            cp = c[c.phase == name]
            for q, true, lab in (("D", TRUE_D[p], "D"), ("eps", TRUE_EPS[p], "ε")):
                cells = []
                for v in VARIANTS:
                    e = cp[f"{v}:{q}"] / true - 1
                    cells.append(f"{100 * e.median():+.1f}" + (f" [{100 * e.min():+.1f}, {100 * e.max():+.1f}]"
                                                               if e.max() - e.min() > 0.002 else ""))
                    rows.append(dict(generator=gen, phase=name, quantity=q, variant=v, median=e.median(),
                                     min=e.min(), max=e.max()))
                lines.append(f"| {gen} ({', '.join(s[0] for s in scen_list)}) | {name} {lab} | " + " | ".join(cells) + " |")
    return "\n".join(lines), pd.DataFrame(rows)


# ------------------------------------------------------------------ pair
def pair_tables(recs, thr_recs):
    d = pd.DataFrame(recs)
    if d.empty:
        return {}, d, {}
    thr = {}
    for s in SEPS:
        v = sum([r["values"] for r in thr_recs if r["sep"] == s], [])
        if v:
            thr[s] = float(np.percentile(v, 99))
    d["err_pbs"] = [r[0] for r in d.fwhm_rel_err]
    d["err_zno"] = [r[1] for r in d.fwhm_rel_err]
    d["flag"] = np.array([r.dev_red > thr.get(r.sep, np.inf) for r in d.itertuples()], bool)
    s1 = pd.read_csv(os.path.join(REV, "study1.csv"))
    s1 = s1[s1.method == "MS-TRF"]
    lines = ["| data | fit | separation | both widths recovered | PbS(400) FWHM error | ZnO(103) FWHM error | "
             "deviance/dof, median | flagged | FWHM at a bound |", "|---|---|---|---|---|---|---|---|---|"]
    for s in SEPS:
        g = s1[s1.separation_fwhm == s]
        lines.append(f"| in-model Study 1 (MS-TRF) | free pair | {s:g} FWHM | {frac(int(g.recovered.sum()), len(g))} | "
                     f"abs. {med_iqr(g['PbS(400)_fwhm_rel_err'])} | abs. {med_iqr(g['ZnO(103)_fwhm_rel_err'])} | "
                     f"{g.chi2_red.median():.3f} | {int((g.chi2_red > thr.get(s, np.inf)).sum())}/{len(g)} | |")
    order = [(s, f) for s, fs in (("V voigt", ["naive"]), ("P pearson7", ["naive"]), ("I instrument", ["naive", "remedy"]),
                                   ("B background", ["naive"]), ("A all", ["naive", "remedy"])) for f in fs]
    for scen, ft in order:
        for s in SEPS:
            g = d[(d.scenario == scen) & (d.fit_type == ft) & (d.sep == s)]
            if g.empty:
                continue
            lines.append(f"| {SCEN_LABEL[scen]} | {'naive' if ft == 'naive' else 'remedy: Caglioti from LaB6'} | {s:g} FWHM | "
                         f"{frac(int(g.recovered.sum()), len(g))} | {med_iqr(g.err_pbs)} | {med_iqr(g.err_zno)} | "
                         f"{g.dev_red.median():.3f} | {frac(int(g.flag.sum()), len(g))} | {int(g.fwhm_at_bound.sum())}/{len(g)} |")
    t = {"Q_pair": "\n".join(lines),
         "Q_thr": "| separation | 99th percentile of deviance/dof at the truth (2,000 clean Study 1 datasets) |\n|---|---|\n"
                  + "\n".join(f"| {s:g} FWHM | {v:.4f} |" for s, v in thr.items())}
    return t, d, thr


# ------------------------------------------------------------------ optics
def optics_tables(recs, thr5):
    if not recs:
        return {}, pd.DataFrame()
    rows = []
    for r in recs:
        for red in ("A", "alpha"):
            jb, je = r[f"{red}:joint_base"], r[f"{red}:joint_exciton"]
            sel = "joint_exciton" if je["bic"] < jb["bic"] else "joint_base"
            for ft in ("joint_base", "joint_exciton", "joint_BIC", "T1", "T2", "T3"):
                f = r[f"{red}:{sel if ft == 'joint_BIC' else ft}"]
                row = dict(d_nm=r["d_nm"], seed=r["seed"], reduction=red, fit=ft, n=r["n_kept"],
                           eg_err=(f["eg"] - r["eg_true"]) * 1000, eu_err=(f["eu"] / r["eu_true"] - 1) * 100,
                           E_max=r["E_max_kept"])
                if ft.startswith("joint"):
                    dim, dof = f["dim"], f["n"] - f["dim"]
                    row.update(chi2_red=f["chi2_red"], flag_mc=f["chi2_red"] > thr5[str(dim)],
                               flag_an=f["chi2_red"] > chi2_dist.ppf(0.99, dof) / dof, at_bound=f["at_bound"],
                               bic_exciton=sel == "joint_exciton")
                rows.append(row)
    d = pd.DataFrame(rows)
    for c in ("flag_mc", "flag_an", "at_bound", "bic_exciton"):
        d[c] = d[c].astype(float)            # NaN for the tangents; avoids object-dtype sums
    lines = ["| thickness | reduction | fit | points kept | Eg error (meV) | Eu error (%) | χ²/dof, median | flagged: MC "
             "threshold (n = 201) | flagged: χ² at actual dof | BIC picks the exciton |", "|---|---|---|---|---|---|---|---|---|---|"]
    lab = {"A": "(a) A = −log₁₀T", "alpha": "(b) α = ln[(1−R)/T]/d"}
    fit_lab = {"joint_base": "joint, no exciton", "joint_exciton": "joint + exciton", "joint_BIC": "joint, BIC choice",
               "T1": "tangent T1", "T2": "tangent T2", "T3": "tangent T3"}
    for th in THICK:
        for red in ("A", "alpha"):
            for ft in ("joint_base", "joint_exciton", "joint_BIC", "T1", "T2", "T3"):
                g = d[(d.d_nm == th) & (d.reduction == red) & (d.fit == ft)]
                if g.empty:
                    continue
                n_ok = int(np.isfinite(g.eg_err).sum())
                joint = ft.startswith("joint")
                lines.append(f"| {th:g} nm | {lab[red]} | {fit_lab[ft]}{'' if n_ok == len(g) else f' ({n_ok}/{len(g)} defined)'} | "
                             f"{int(g.n.median())} | {med_iqr(g.eg_err, 1.0, '{:+.0f}')} | {med_iqr(g.eu_err, 1.0, '{:+.0f}')} | "
                             + (f"{g.chi2_red.median():.2f} | {frac(int(g.flag_mc.sum()), len(g))} | "
                                f"{frac(int(g.flag_an.sum()), len(g))} | "
                                + (f"{int(g.bic_exciton.sum())}/{len(g)}" if ft == "joint_BIC" else "") + " |"
                                if joint else "– | – | – | |"))
    t = {"O_optics": "\n".join(lines)}
    # in-model Study 5 E1 for comparison
    s5 = pd.read_csv(os.path.join(REV, "study5.csv"))
    e1 = s5[s5.scenario.str.startswith("E1")]
    lines = ["| in-model Study 5 E1 (α given directly, Gaussian noise) | Eg error (meV) | Eu error (%) | flagged (MC) |",
             "|---|---|---|---|"]
    for ft in ("tangent", "joint_base", "joint_extended"):
        g = e1[e1.fit_type == ft]
        fl = "–" if ft == "tangent" else frac(int((g.chi2_red > g.dim.map(lambda k: thr5[str(int(k))])).sum()), len(g))
        lines.append(f"| {ft} | {med_iqr(g.eg_err_meV, 1.0, '{:+.0f}')} | {med_iqr(g.eu_err_pct, 1.0, '{:+.0f}')} | {fl} |")
    t["O_study5"] = "\n".join(lines)
    return t, d


# ------------------------------------------------------------------ in-model references
def inmodel_tables(thr4):
    lines = ["| in-model data | fit | ZnO D | ZnO ε | PbS D | PbS ε | flagged |", "|---|---|---|---|---|---|---|"]
    s4 = pd.read_csv(os.path.join(REV, "study4.csv"))
    s4 = s4.loc[s4.groupby(["scenario", "fit_type", "seed"]).chi2.idxmin()]
    for scen in ("S0 clean", "S1 hump", "S2 instrument", "S5 combined"):
        for ft in ("naive", "remedy"):
            g = s4[(s4.scenario == scen) & (s4.fit_type == ft)]
            if g.empty:
                continue
            cells = [med_iqr(g[f"{p}_{q}_rel_err"]) for p in PHASES for q in ("D", "eps")]
            lab = "Study 4 S0 clean (the same datasets as Study 2 WH)" if scen.startswith("S0") else f"Study 4 {scen}"
            lines.append(f"| {lab} | {ft} | " + " | ".join(cells)
                         + f" | {frac(int((g.chi2_red > thr4).sum()), len(g))} |")
    return {"R_inmodel": "\n".join(lines)}


def lab6_table(recs):
    if not recs:
        return {}
    uvw = np.array([r["uvw"] for r in recs])
    dev = np.array([[p["dev_red"] for p in r["peaks"]] for r in recs])
    from thinfit.profiles import caglioti_fwhm
    u = oom.fine_grid()
    import oom_runs as R
    ka1 = oom.Instrument(lines=oom.CU_KA_LINES[:2], radius=R.INSTRUMENT.radius, slit_mm=R.INSTRUMENT.slit_mm,
                         s_half=R.INSTRUMENT.s_half, h_half=R.INSTRUMENT.h_half)
    lines = ["| 2θ (°) | exact instrument FWHM, Ka1 lines only | LaB6 pseudo-Voigt FWHM, median | Caglioti, median | "
             "LaB6 fit deviance/dof, median |", "|---|---|---|---|---|"]
    pos = oom.lab6_positions()
    fw = np.array([[p["fwhm"] for p in r["peaks"]] for r in recs])
    for j, p in enumerate(pos):
        if j % 2:
            continue
        w_exact = oom.measure_width(u, ka1.kernel(u, p))[0]
        cag = np.median([caglioti_fwhm(p, *x) for x in uvw])
        lines.append(f"| {p:.2f} | {w_exact:.4f} | {np.median(fw[:, j]):.4f} | {cag:.4f} | {np.median(dev[:, j]):.2f} |")
    lines.append(f"\nCaglioti U, V, W (deg²), median over {len(recs)} calibrations: "
                 + ", ".join(f"{v:.5f}" for v in np.median(uvw, axis=0)))
    return {"L_lab6": "\n".join(lines)}


# ------------------------------------------------------------------ figure
def figure(best, dec, pair, optics, fig_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import figures as F
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.4), gridspec_kw=dict(hspace=0.48, wspace=0.32))
    fs = 7
    cols = {"ZnO": F.S1, "PbS": F.S2}
    short = {("V voigt", "naive"): "V", ("P pearson7", "naive"): "P", ("I instrument", "naive"): "I",
             ("I instrument", "remedy"): "I+r", ("B background", "naive"): "B", ("B background", "remedy"): "B+r",
             ("A all", "naive"): "A", ("A all", "remedy"): "A+r"}
    for ax, q, title in ((axes[0, 0], "eps", "(a) microstrain ε"), (axes[0, 1], "D", "(b) crystallite size D")):
        for j, (scen, ft) in enumerate(FIT_ORDER):
            g = best[(best.scenario == scen) & (best.fit_type == ft)]
            for k, p in enumerate(PHASES):
                if g.empty:
                    continue
                v = 100 * g[f"{p}_{q}_rel_err"]
                xx = j + (k - 0.5) * 0.28
                ax.plot([xx, xx], np.percentile(v, [25, 75]), color=cols[p], lw=1.6, solid_capstyle="round")
                ax.plot(xx, v.median(), "o", color=cols[p], ms=4, label=p if j == 0 else None)
                c = dec[(dec.scenario == scen) & (dec.fit_type == ft) & (dec.phase == p) & (dec.quantity == q)]
                if len(c):
                    ax.plot(xx, 100 * c.convention.iloc[0], "D", mfc="none", mec=F.INK, ms=4, mew=0.8,
                            label="WH convention on exact widths" if (j == 0 and k == 0) else None)
        ax.axhline(0, color=F.INK2, lw=0.7)
        ax.set_xticks(range(len(FIT_ORDER)))
        ax.set_xticklabels([short[x] for x in FIT_ORDER], fontsize=fs - 0.5)
        ax.set_ylabel("error (%)", fontsize=fs)
        ax.set_title(title + ", median and IQR", fontsize=fs + 0.5, loc="left")
        ax.tick_params(labelsize=fs - 0.5)
        if q == "eps":
            fig.legend(*ax.get_legend_handles_labels(), fontsize=fs - 0.5, frameon=False, ncol=3,
                       loc="lower center", bbox_to_anchor=(0.5, 0.955), handlelength=1.2)
    ax = axes[1, 0]
    s1 = pd.read_csv(os.path.join(REV, "study1.csv"))
    s1 = s1[s1.method == "MS-TRF"]
    series = [("in-model (Study 1)", None, F.INK, "-"), ("V: Voigt", ("V voigt", "naive"), F.S1, "-"),
              ("P: Pearson VII", ("P pearson7", "naive"), F.S2, "-"),
              ("I: instrument, remedy", ("I instrument", "remedy"), F.S3, "-"),
              ("A: all, remedy", ("A all", "remedy"), F.INK2, "--")]
    for lab, key, c, ls in series:
        if key is None:
            y = [100 * s1[s1.separation_fwhm == s].recovered.mean() for s in SEPS]
        else:
            g = pair[(pair.scenario == key[0]) & (pair.fit_type == key[1])]
            if g.empty:
                continue
            y = [100 * g[g.sep == s].recovered.mean() for s in SEPS]
        ax.plot(SEPS, y, ls, marker="o", ms=3.5, color=c, lw=1.3, label=lab)
    ax.set_xticks(SEPS)
    ax.set_xlabel("separation (FWHM)", fontsize=fs)
    ax.set_ylabel("both widths within 5 % (%)", fontsize=fs)
    ax.set_ylim(-3, 103)
    ax.set_title("(c) isolated pair: recovery", fontsize=fs + 0.5, loc="left")
    ax.legend(fontsize=fs - 1.5, frameon=False, loc="upper left", handlelength=1.6)
    ax.tick_params(labelsize=fs - 0.5)
    ax = axes[1, 1]
    if not optics.empty:
        YLO = -170
        off = []
        fits = [("joint_BIC", "joint (BIC)", "o"), ("T1", "T1", "s"), ("T2", "T2", "^"), ("T3", "T3", "v")]
        reds = [("alpha", F.S1, "(b) α"), ("A", F.S2, "(a) A")]
        for i, th in enumerate(THICK):
            for k, (red, c, rl) in enumerate(reds):
                for m, (ft, fl, mk) in enumerate(fits):
                    g = optics[(optics.d_nm == th) & (optics.reduction == red) & (optics.fit == ft)].eg_err.dropna()
                    if g.empty:
                        continue
                    xx = i + (k * 4 + m - 3.5) * 0.09
                    n_all = len(optics[(optics.d_nm == th) & (optics.reduction == red) & (optics.fit == ft)])
                    med = g.median()
                    if med < YLO:                # off scale: marker on the lower edge, value written beside it
                        ax.plot(xx, YLO + 8, mk, color=c, ms=3.5, mfc="white", mew=0.9, clip_on=False)
                        off.append(f"{rl} {fl}, {th:g} nm: {med:.0f} meV ({len(g)}/{n_all} defined)")
                        continue
                    ax.plot([xx, xx], np.clip(np.percentile(g, [25, 75]), YLO, None), color=c, lw=1.2)
                    ax.plot(xx, med, mk, color=c, ms=3.5, mfc=c if ft == "joint_BIC" else "white", mew=0.9,
                            label=f"{rl}: {fl}" if i == 0 else None)
        ax.axhline(0, color=F.INK2, lw=0.7)
        ax.set_xticks(range(len(THICK)))
        ax.set_xticklabels([f"{t:g} nm" for t in THICK], fontsize=fs - 0.5)
        ax.set_ylabel("Eg error (meV)", fontsize=fs)
        ax.set_title("(d) film on glass: band gap", fontsize=fs + 0.5, loc="left")
        ax.set_ylim(YLO, 150)
        if off:
            ax.text(0.98, 0.97, "off scale (markers on the lower edge):\n" + "\n".join(off), transform=ax.transAxes,
                    fontsize=fs - 2.5, color=F.INK2, va="top", ha="right")
        ax.legend(fontsize=fs - 2, frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.1),
                  handlelength=1.0, columnspacing=0.8)
        ax.tick_params(labelsize=fs - 0.5)
    os.makedirs(os.path.dirname(fig_path), exist_ok=True)
    fig.savefig(fig_path, bbox_inches="tight", dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default=os.path.join(REV, "oom"))
    ap.add_argument("--figures", default=os.path.join(ROOT, "figures", "revision"))
    a = ap.parse_args()
    out_dir = os.path.join(a.src, "analysis")
    os.makedirs(out_dir, exist_ok=True)
    thr = thresholds()
    thr4 = thr["study4"]["threshold"]
    thr5 = {k: v["threshold"] for k, v in thr["study5"].items()}
    tables = {}
    pat = load(a.src, "pattern")
    best, both = best_pattern(pat)
    seeds = sorted(set(best.seed)) if len(best) else []
    conv, mism = convention_table(seeds, best.to_dict("records") if len(best) else [])
    conv.to_csv(os.path.join(out_dir, "convention.csv"), index=False, lineterminator="\n")
    print(f"convention references: {len(conv)} rows; regenerated true widths differing from the run: {mism}")
    if len(best):
        t, rows, dec = pattern_tables(best, both, conv, thr4)
        tables.update(t)
        rows.to_csv(os.path.join(out_dir, "pattern_summary.csv"), index=False, lineterminator="\n")
        dec.to_csv(os.path.join(out_dir, "pattern_decomposition.csv"), index=False, lineterminator="\n")
        best.drop(columns=["x"]).to_csv(os.path.join(out_dir, "pattern_best.csv"), index=False, lineterminator="\n")
    else:
        dec = pd.DataFrame()
    if len(conv):
        txt, vrows = variant_table(conv)
        tables["P_variants"] = txt
        vrows.to_csv(os.path.join(out_dir, "convention_variants.csv"), index=False, lineterminator="\n")
    t, pair, pthr = pair_tables(load(a.src, "pair"), load(a.src, "pair_thr"))
    tables.update(t)
    if len(pair):
        pair.drop(columns=["x"]).to_csv(os.path.join(out_dir, "pair.csv"), index=False, lineterminator="\n")
    t, opt = optics_tables(load(a.src, "optics"), thr5)
    tables.update(t)
    if len(opt):
        opt.to_csv(os.path.join(out_dir, "optics.csv"), index=False, lineterminator="\n")
    tables.update(inmodel_tables(thr4))
    tables.update(lab6_table(load(a.src, "lab6")))
    for k, v in tables.items():
        print(f"\n== {k}\n{v}")
    fill_report(os.path.join(a.src, "OOM_REPORT.md"), tables)
    if len(best):
        figure(best, dec, pair, opt, os.path.join(a.figures, "fig_oom.png"))


if __name__ == "__main__":
    main()
