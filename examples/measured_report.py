"""Tables and figure of the measured-data case studies (reads results/measured/case_*/*.csv).

Fills the tables of results/measured/MEASURED_REPORT.md between <!-- BEGIN name --> and
<!-- END name --> markers (prose untouched) and writes figures/measured/fig_measured_cases.png.
Usage: python examples/measured_report.py [--res results/measured] [--figures figures/measured]
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2 as chi2_dist

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import measured_cases as MC  # noqa: E402
import measured_tools as T  # noqa: E402
from analyze_hp import fill_report  # noqa: E402
from thinfit.scherrer import scherrer_size  # noqa: E402

LAB = MC.A_LAB


def _ci(lo, hi, f="{:.3f}"):
    return f"[{f.format(lo)}, {f.format(hi)}]"


def case_a(res):
    fits = pd.read_csv(os.path.join(res, "case_A", "fits.csv"))
    sizes = pd.read_csv(os.path.join(res, "case_A", "sizes.csv"))
    boot = pd.read_csv(os.path.join(res, "case_A", "bootstrap.csv"))
    t = {}
    full = fits[fits.range == "10-45"]
    q, c = (full[(full.width == "free") & (full.bg == bg)].iloc[0] for bg in (2, 6))
    bq, bc = (boot[(boot.width == "free") & (boot.bg == bg)] for bg in (2, 6))
    w = fits[fits.range == "28-40"]
    wq, wc = (w[w.bg == bg].iloc[0] for bg in (2, 6))
    lines = ["| reflection | FWHM, quadratic (°) [95 % CI] | FWHM, Chebyshev-6 (°) [95 % CI] | change | "
             "check: 28–40° range, quadratic → Chebyshev-6 |", "|---|---|---|---|---|"]
    for lab in LAB:
        k = f"fwhm_{lab}"
        lines.append(f"| {lab} | {q[k]:.4f} {_ci(*T.interval95(bq[k]), '{:.4f}')} | {c[k]:.4f} "
                     f"{_ci(*T.interval95(bc[k]), '{:.4f}')} | {100 * (c[k] / q[k] - 1):+.1f} % | "
                     f"{wq[k]:.4f} → {wc[k]:.4f} ({100 * (wc[k] / wq[k] - 1):+.1f} %) |")
    t["A_widths"] = "\n".join(lines)
    # sizes vs assumed instrument
    insts = list(MC.A_INST)
    lines = ["| method | reflection | " + " | ".join(f"inst {i:.2f}°" for i in insts) + " | change 0 → 0.10° |",
             "|---|---|" + "---|" * (len(insts) + 1)]
    for meth in ["single-peak Scherrer", "whole-pattern Scherrer, bg 2", "whole-pattern Scherrer, bg 6"]:
        for lab in LAB:
            g = sizes[(sizes.method == meth) & (sizes.peak == lab)].set_index("inst").D_nm
            lines.append(f"| {meth.replace('bg 2', 'quadratic bg').replace('bg 6', 'Chebyshev-6 bg')} | {lab} | "
                         + " | ".join(f"{g[i]:.1f}" for i in insts) + f" | {100 * (g[0.10] / g[0.0] - 1):+.0f} % |")
    for bg, name in ((2, "quadratic"), (6, "Chebyshev-6")):
        g = fits[(fits.width == "wh") & (fits.bg == bg)].set_index("inst")
        cells = []
        for i in insts:
            at = " (bound)" if g.loc[i, "D_nm"] >= 499.9 else ""
            cells.append(f"{g.loc[i, 'D_nm']:.1f}{at}, ε {g.loc[i, 'eps']:.1e}")
        lines.append(f"| WH, three reflections, {name} bg | D, ε | " + " | ".join(cells) + " | |")
    for i in (0.0, 0.08):
        b = boot[(boot.width == "wh") & (boot.inst == i)]
        lo, hi = T.interval95(b.D_nm)
        elo, ehi = T.interval95(b.eps)
        n_bound = int((b.D_nm >= 499.9).sum())
        lines.append(f"| WH Chebyshev-6, bootstrap 95 % CI, inst {i:.2f}° | D, ε | D {lo:.0f}–{hi:.0f} nm "
                     f"({n_bound}/{len(b)} replicates at the 500 nm bound); ε {elo:.1e}–{ehi:.1e} | | | | |")
    t["A_sizes"] = "\n".join(lines)
    # misfit test
    lines = ["| model (10–45°, 690 points) | parameters | deviance/dof | MC threshold (95th percentile of B = 200 "
             "refits) | flagged |", "|---|---|---|---|---|"]
    for (wd, bg, inst), g in boot.groupby(["width", "bg", "inst"]):
        f = full[(full.width == wd) & (full.bg == bg) & (full.inst == inst)].iloc[0]
        thr = float(np.percentile(g.dev_dof, 95))
        name = f"{'free widths' if wd == 'free' else 'WH'}, {'quadratic' if bg == 2 else 'Chebyshev-6'} bg" + \
            (f", inst {inst:.2f}°" if wd == "wh" else "")
        lines.append(f"| {name} | {int(f.dim)} | {f.dev_dof:.2f} | {thr:.3f} | {'yes' if f.dev_dof > thr else 'no'} |")
    t["A_misfit"] = "\n".join(lines)
    k = pd.read_csv(os.path.join(res, "case_A", "ka2_check.csv"))
    lines = ["| fit | reflection | with Kα2: FWHM (°), D (nm), deviance/dof | without Kα2: FWHM (°), D (nm), "
             "deviance/dof |", "|---|---|---|---|"]
    for lab in LAB:
        for fit in (f"single peak {lab}", "whole scan, bg 6", "whole scan, bg 2"):
            g = k[k.fit == fit].set_index("ka2")
            cells = []
            for ka2 in (True, False):
                w_ = g.loc[ka2, f"fwhm_{lab}"]
                pos_ = g.loc[ka2, f"pos_{lab}"]
                cells.append(f"{w_:.4f}, {scherrer_size(pos_, w_):.1f}, {g.loc[ka2, 'dev_dof']:.2f}")
            name = fit.replace("bg 6", "Chebyshev-6 bg").replace("bg 2", "quadratic bg")
            lines.append(f"| {name} | {lab} | {cells[0]} | {cells[1]} |")
    t["A_ka2"] = "\n".join(lines)
    return t, dict(fits=fits, sizes=sizes, boot=boot)


def case_b(res):
    s = pd.read_csv(os.path.join(res, "case_B", "summary.csv"))
    lines = ["| fit | Kα2 | points | parameters | χ²/dof | starts within Δχ² ≤ 1 | distinct solutions within "
             "Δχ² ≤ 1 | ITO(400) FWHM (°) | ZnO(101) FWHM (°) | range of the pair FWHMs within Δχ² ≤ 1 |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in s.sort_values(["ka2", "kind"], ascending=[False, True]).iterrows():
        rng = (f"{r['fwhm_ITO(400)_min_within_1']:.4f}–{r['fwhm_ITO(400)_max_within_1']:.4f}; "
               f"{r['fwhm_ZnO(101)_min_within_1']:.4f}–{r['fwhm_ZnO(101)_max_within_1']:.4f}")
        lines.append(f"| {'pair alone (35.0–36.9°)' if r.kind == 'alone' else 'whole pattern (29–66°, 14 reflections)'}"
                     f" | {'yes' if r.ka2 else 'no'} | {r.n_points} | {r.dim} | {r.chi2_dof:.2f} | "
                     f"{r.n_within_1}/{r.starts} | {r.n_distinct_within_1} | {r['fwhm_ITO(400)']:.4f} | "
                     f"{r['fwhm_ZnO(101)']:.4f} | {rng} |")
    return {"B": "\n".join(lines)}, s


def case_c(res):
    d = pd.read_csv(os.path.join(res, "case_C", "edge.csv"))
    lines = ["| fit range | method | Eg (eV) [95 % CI] | Eu (meV) [95 % CI] | BIC | ΔBIC vs joint |",
             "|---|---|---|---|---|---|"]
    for rname, g in d.groupby("range", sort=False):
        b0 = g[g.method == "joint"].bic.iloc[0]
        lab = {"main": "2.90–3.90 eV, step masked", "below_step": "2.90–3.54 eV (below the step)"}[rname]
        for _, r in g.iterrows():
            ci_eg = _ci(r.Eg_lo, r.Eg_hi) if pd.notna(r.get("Eg_lo")) else ""
            ci_eu = _ci(1e3 * r.Eu_lo, 1e3 * r.Eu_hi, "{:.0f}") if pd.notna(r.get("Eu_lo")) else ""
            eu = (f"{1e3 * r.Eu:.0f}" if pd.notna(r.Eu) else "–") + (f" {ci_eu}" if ci_eu else "")
            ci_eu = ""
            if r.method == "joint + exciton":
                eu += f"; exciton at {r.E_x:.3f} eV, width {r.s_x:.3f} eV{' (at its 0.15 eV bound)' if r.s_x >= 0.99 * 0.15 else ''}"
            bic = f"{r.bic:.1f} (χ²/dof {r.chi2_red:.0f})" if pd.notna(r.bic) else "–"
            dbic = f"{r.bic - b0:+.1f}" if pd.notna(r.bic) else "–"
            lines.append(f"| {lab} | {r.method} | {r.Eg:.3f} {ci_eg} | {eu} {ci_eu} | {bic} | {dbic} |")
    return {"C": "\n".join(lines)}, d


def case_d(res):
    d = pd.read_csv(os.path.join(res, "case_D", "films.csv"))
    lines = ["| film | thickness (nm) | fit window (eV) | BIC choice (ΔBIC m=2 − m=½) | joint Eg, m=½ (eV) "
             "[bootstrap 95 % CI] | joint Eu (eV) | χ²/dof (robust σ) | T1 / T2 / T3 (eV) | tangent spread (eV) | "
             "CI width (eV) | published Eg (eV) |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in d.iterrows():
        choice = "½" if r.m_bic == 0.5 else "2"
        tie = " (tie: pure exponential)" if abs(r.dBIC_m2_minus_mhalf) < 1e-6 else ""
        lines.append(f"| {r['sample']} | {r.thickness_nm:.0f} | {r.e_lo:.2f}–{r.e_hi:.2f} | m={choice} "
                     f"({r.dBIC_m2_minus_mhalf:+.0f}){tie} | {r.Eg_mhalf:.3f} {_ci(r.Eg_boot_lo, r.Eg_boot_hi)} | "
                     f"{r.Eu_mhalf:.2f} | {r.chi2_red_mhalf:.1e} | {r.T1:.2f} / {r.T2:.2f} / {r.T3:.2f} | {r.tangent_spread:.3f} | "
                     f"{r.boot_width:.3f} | {r.Eg_pub:.2f} |")
    return {"D": "\n".join(lines)}, d


def case_e(res):
    e = pd.read_csv(os.path.join(res, "case_E", "scherrer.csv"))
    w = e.pivot_table(index=["Sample", "file"], columns="bg",
                      values=["fwhm_deg", "D_nm", "dev_dof", "eta", "pos"]).reset_index()
    pub = e.drop_duplicates("Sample").set_index("Sample")
    lines = ["| film | FWHM (°), quadratic → Chebyshev-6 | η | D (nm), quadratic → Chebyshev-6 | change | "
             "deviance/dof, quadratic / Chebyshev-6 (χ² 95 % point) | published FWHM (°), D (nm) |",
             "|---|---|---|---|---|---|---|"]
    rows = []
    for _, r in w.iterrows():
        s = r[("Sample", "")]
        m = MC.model_e(r[("file", "")], 2)
        thr = {bg: chi2_dist.ppf(0.95, len(m.y) - dim) / (len(m.y) - dim) for bg, dim in ((2, 7), (6, 11))}
        dq, dc = r[("D_nm", 2)], r[("D_nm", 6)]
        rows.append(dict(Sample=s, Dq=dq, Dc=dc, Dpub=pub.loc[s, "D_pub_nm"], flag_q=r[("dev_dof", 2)] > thr[2],
                         flag_c=r[("dev_dof", 6)] > thr[6]))
        lines.append(f"| {s} | {r[('fwhm_deg', 2)]:.2f} → {r[('fwhm_deg', 6)]:.2f} | {r[('eta', 2)]:.2f} → "
                     f"{r[('eta', 6)]:.2f} | {dq:.2f} → {dc:.2f} | {100 * (dc / dq - 1):+.0f} % | "
                     f"{r[('dev_dof', 2)]:.3f}{' *' if rows[-1]['flag_q'] else ''} / {r[('dev_dof', 6)]:.3f}"
                     f"{' *' if rows[-1]['flag_c'] else ''} ({thr[2]:.3f} / {thr[6]:.3f}) | "
                     f"{np.rad2deg(pub.loc[s, 'FWHM_rad']):.2f}, {pub.loc[s, 'D_pub_nm']:.2f} |")
    return {"E": "\n".join(lines)}, pd.DataFrame(rows)


def figure(A, Bs, Cd, D, E, res, fig_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import figures as F
    from thinfit.absorption import AbsorptionEdgeModel  # noqa: F401
    cols = [F.S1, F.S2, F.S3]
    fig = plt.figure(figsize=(3.4, 9.6))
    gs = fig.add_gridspec(5, 1, height_ratios=[1, 0.8, 1, 1.05, 0.95], hspace=0.62)
    fs = 7
    # (a) case A: size vs assumed instrument width
    ax = fig.add_subplot(gs[0])
    s = A["sizes"]
    for lab, c in zip(LAB, cols):
        g = s[(s.method == "single-peak Scherrer") & (s.peak == lab)]
        ax.plot(g.inst, g.D_nm, "-o", color=c, ms=3.5, lw=1.5, label=f"Scherrer {lab}")
    whq = A["fits"][(A["fits"].width == "wh") & (A["fits"].bg == 2)]
    ax.plot(whq.inst, whq.D_nm, "--s", color=F.INK, ms=3.5, lw=1.2, label="WH, quadratic bg")
    ax.set_xlabel("Assumed instrumental FWHM (°)", fontsize=fs)
    ax.set_ylabel("Size D (nm)", fontsize=fs)
    ax.set_title("(a) ZnO raw scan: size vs assumed instrument", fontsize=fs + 0.5, loc="left", color=F.INK)
    ax.text(0.1, 31, "WH, Chebyshev-6 bg: D at the 500 nm bound", fontsize=6, color=F.INK2, ha="right")
    ax.set_ylim(28, 82)
    ax.legend(fontsize=5.8, ncol=2, loc="upper left", bbox_to_anchor=(0, 0.93), handlelength=1.6)
    ax.tick_params(labelsize=fs)
    # (b) case B: pair widths
    ax = fig.add_subplot(gs[1])
    labels = ["alone, Kα2", "whole, Kα2", "alone, no Kα2", "whole, no Kα2"]
    order = [("alone", True), ("whole", True), ("alone", False), ("whole", False)]
    for k, lab in enumerate(MC.B_PAIR):
        vals = [Bs[(Bs.kind == kd) & (Bs.ka2 == ka)][f"fwhm_{lab}"].iloc[0] for kd, ka in order]
        ax.plot(np.arange(4) + (k - 0.5) * 0.18, vals, "o", color=cols[k], ms=4.5, label=lab)
    ax.set_xticks(range(4), labels, fontsize=fs - 0.5)
    ax.set_ylabel("FWHM (°)", fontsize=fs)
    ax.set_ylim(0.13, 0.23)
    ax.set_title("(b) ZnO/ITO pair 0.8° apart: one solution in every fit", fontsize=fs + 0.5, loc="left",
                 color=F.INK)
    ax.legend(fontsize=6, loc="upper left", ncol=2)
    ax.tick_params(labelsize=fs)
    # (c) case C: Tauc plot with joint fits and the Eg of each method
    ax = fig.add_subplot(gs[2])
    Ec, Aabs = MC.data_c("main")
    ax.plot(Ec, (Aabs * Ec) ** 2, "o", ms=1.6, color="#a3a29d", label="data (348–349 nm masked)")
    for key, c, lab in ((0, F.S1, "joint"), (1, F.S2, "joint + exciton")):
        m = MC.edge_model(Ec, Aabs, 0.5, key == 1)
        x = np.load(os.path.join(res, "case_C", f"best_{key}.npy"))
        ax.plot(m.E, (m.simulate(x) * m.E) ** 2, color=c, lw=1.4, label=lab)
    main = Cd[Cd.range == "main"]
    ytop = ((Aabs * Ec) ** 2).max() * 1.05
    for _, r in main.iterrows():
        c = {"joint": F.S1, "joint + exciton": F.S2}.get(r.method, F.INK2)
        ax.plot([r.Eg, r.Eg], [0, ytop * 0.12], color=c, lw=1.2)
        if r.method in ("T1", "T2", "T3"):
            ax.text(r.Eg, ytop * 0.14, r.method, fontsize=5.8, ha="center", color=F.INK2)
    ax.set_xlabel("E (eV)", fontsize=fs)
    ax.set_ylabel("(A·E)² (arb.)", fontsize=fs)
    ax.set_title("(c) ZnO UV-Vis: Eg by method (ticks)", fontsize=fs + 0.5, loc="left", color=F.INK)
    ax.legend(fontsize=5.8, loc="upper left")
    ax.tick_params(labelsize=fs)
    # (d) case D: tangent spread vs bootstrap CI per film
    ax = fig.add_subplot(gs[3])
    d = D.sort_values("Eg_pub").reset_index(drop=True)
    yy = np.arange(len(d))
    ax.hlines(yy, d[["T1", "T2", "T3"]].min(axis=1), d[["T1", "T2", "T3"]].max(axis=1), color="#a3a29d", lw=4,
              label="T1–T3 range")
    ax.errorbar(d.Eg_mhalf, yy, xerr=[d.Eg_mhalf - d.Eg_boot_lo, d.Eg_boot_hi - d.Eg_mhalf], fmt="o", ms=3,
                color=F.S1, lw=1, capsize=1.5, label="joint fit, 95 % CI")
    ax.plot(d.Eg_pub, yy, "x", color=F.S2, ms=4, label="published")
    ax.set_yticks(yy, d["sample"], fontsize=6)
    ax.set_xlabel("Eg (eV)", fontsize=fs)
    ax.set_title("(d) InAlN UV-Vis, 12 films", fontsize=fs + 0.5, loc="left", color=F.INK)
    ax.legend(fontsize=5.8, loc="lower right")
    ax.tick_params(labelsize=fs)
    # (e) case E: Scherrer D with two backgrounds
    ax = fig.add_subplot(gs[4])
    e = E.sort_values("Dpub").reset_index(drop=True)
    xx = np.arange(len(e))
    ax.vlines(xx, e.Dc, e.Dq, color=GRIDC, lw=1)
    ax.plot(xx, e.Dq, "o", color=F.S1, ms=3.5, label="quadratic bg")
    ax.plot(xx, e.Dc, "s", color=F.S2, ms=3.5, label="Chebyshev-6 bg")
    ax.plot(xx, e.Dpub, "x", color=F.INK, ms=4, label="published")
    ax.set_xticks(xx, e.Sample, rotation=90, fontsize=6)
    ax.set_ylabel("Scherrer D (nm)", fontsize=fs)
    ax.set_title("(e) InAlN (002): size vs background model", fontsize=fs + 0.5, loc="left", color=F.INK)
    ax.legend(fontsize=5.8, ncol=3, loc="upper left")
    ax.set_ylim(0.8, 3.4)
    ax.tick_params(labelsize=fs)
    os.makedirs(fig_dir, exist_ok=True)
    fig.savefig(os.path.join(fig_dir, "fig_measured_cases.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)


GRIDC = "#c9c8c3"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", default=os.path.join(ROOT, "results", "measured"))
    ap.add_argument("--figures", default=os.path.join(ROOT, "figures", "measured"))
    a = ap.parse_args()
    tA, A = case_a(a.res)
    tB, Bs = case_b(a.res)
    tC, Cd = case_c(a.res)
    tD, D = case_d(a.res)
    tE, E = case_e(a.res)
    tables = {**tA, **tB, **tC, **tD, **tE}
    fill_report(os.path.join(a.res, "MEASURED_REPORT.md"), tables)
    figure(A, Bs, Cd, D, E, a.res, a.figures)
    return tables


if __name__ == "__main__":
    for k, v in main().items():
        print(f"== {k}\n{v}\n")
