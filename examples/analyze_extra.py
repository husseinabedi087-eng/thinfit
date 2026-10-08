"""Statistics, figures and tables for the additional studies 6-8.

Reads results/full/study6.csv, study7.csv, study8*.csv (from extra_studies.py) and, for the
comparisons, the existing full-study analysis tables (results/full/analysis/study3/4/5.csv),
which are only read, never written. Writes results/full/analysis_extra/ (tables, report_extra.md)
and figures/full/fig8-fig10.

Usage:  python examples/analyze_extra.py [--only A,B,C]
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import pilot  # noqa: E402
import figures  # noqa: E402
from analyze_full import holm, paired_wilcoxon, fmt  # noqa: E402
from summary import _table  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

FULL = os.path.join(ROOT, "results", "full")
DST = os.path.join(FULL, "analysis_extra")
FIG = os.path.join(ROOT, "figures", "full")
figures.OBJECTIVE = "deviance"


def pct1(v):
    return f"{v:+.1f}"


def miqr_table(d, keys, cols):
    return _table(d, keys, {name: (col, pct1) for name, col in cols.items()})


# ======================================================================= Part A: Study 6
def wh_comparators(best4):
    """Study-4 WH D errors (%) per scenario/seed: naive, and the best available model.

    best available = remedied fit where a remedy exists (S1, S2, S3, S5), naive otherwise.
    ZnO(002): in split-(00l) models the (00l) phase size against the c-axis truth (150 nm).
    """
    rows = []
    for (scen, seed), g in best4.groupby(["scenario", "seed"], sort=False):
        naive = g[g.fit_type == "naive"].iloc[0]
        best = g[g.fit_type == "remedy"].iloc[0] if (g.fit_type == "remedy").any() else naive
        for kind, r in (("WH naive", naive), ("WH best", best)):
            zno_002 = ((r.ZnO00l_D_fit - 150.0) / 150.0 * 100 if pd.notna(r.get("ZnO00l_D_fit", np.nan))
                       else r.ZnO_D_rel_err * 100)
            rows.append(dict(scenario=scen, seed=seed, kind=kind, fit_type=r.fit_type,
                             ZnO=r.ZnO_D_rel_err * 100, ZnO_002=zno_002, PbS=r.PbS_D_rel_err * 100))
    return pd.DataFrame(rows)


def part_a(md):
    d = pd.read_csv(os.path.join(FULL, "study6.csv"))
    best4 = pd.read_csv(os.path.join(FULL, "analysis", "study4.csv"))
    scen_order = list(pilot.STUDY4)
    d["label"] = d.peak + np.where(d.variant == "aware", " + ZnO(103)", "")
    labels = ["ZnO(002)", "ZnO(101)", "PbS(200)", "PbS(400)", "PbS(400) + ZnO(103)"]
    d = d.assign(_s=d.scenario.map(scen_order.index), _l=d.label.map(labels.index)) \
         .sort_values(["_s", "_l", "seed"]).drop(columns=["_s", "_l"])
    d["residual_b"] = d.D_b_err_pct - d.D_strain_only_err_pct  # what is left after the strain bias
    t = miqr_table(d, ["scenario", "label"], {
        "D err (a) uncorrected %": "D_a_err_pct", "D err (b) instrument-corrected %": "D_b_err_pct",
        "strain-only bias %": "D_strain_only_err_pct", "(b) minus strain-only %": "residual_b"})
    t["D_b undefined"] = [f"{int(g.D_b.isna().sum())}/{len(g)}" for _, g in d.groupby(["scenario", "label"], sort=False)]
    t["median dev/dof"] = [f"{g.dev_red.median():.2f}" for _, g in d.groupby(["scenario", "label"], sort=False)]
    t.to_csv(os.path.join(DST, "study6_errors.csv"), index=False)
    # strain-only bias per reflection (identical in every scenario except ZnO(002) in S3/S5)
    so = (d.groupby(["label", d.D_true.astype(int).rename("D_true_nm")]).D_strain_only_err_pct
          .agg(["median", "min", "max"]).round(1).reset_index())
    so.to_csv(os.path.join(DST, "study6_strain_only.csv"), index=False)
    # comparison with WH (study 4, better of two fits)
    wh = wh_comparators(best4)
    rows = []
    for scen in scen_order:
        whb = wh[(wh.scenario == scen) & (wh.kind == "WH best")].set_index("seed")
        for lab in labels:
            g = d[(d.scenario == scen) & (d.label == lab)].set_index("seed")
            col = "ZnO_002" if lab == "ZnO(002)" else ("ZnO" if lab.startswith("ZnO") else "PbS")
            for var in ("a", "b"):
                s = g[f"D_{var}_err_pct"].abs()
                w = whb[col].abs().reindex(s.index)
                n, med, p = paired_wilcoxon(s.values, w.values)
                rows.append(dict(scenario=scen, reflection=lab, scherrer=var, wh_model=whb.fit_type.iloc[0],
                                 n=n, median_abs_scherrer=s.median(), median_abs_wh=w.median(),
                                 median_diff=med, p=p))
    cmp_ = pd.DataFrame(rows)
    cmp_["p_holm"] = holm(cmp_.p.values)
    cmp_.to_csv(os.path.join(DST, "stats_study6_vs_wh.csv"), index=False)
    whs = miqr_table(wh.assign(_s=wh.scenario.map(scen_order.index)).sort_values(["_s", "kind"]),
                     ["scenario", "kind"], {"ZnO D err %": "ZnO", "ZnO(002)/(00l) D err %": "ZnO_002",
                                            "PbS D err %": "PbS"})
    whs.to_csv(os.path.join(DST, "study6_wh_reference.csv"), index=False)
    md += ["\n## Study 6: single-peak Scherrer baseline vs whole-pattern WH\n",
           "Single reflection in a +-0.8 deg window, pseudo-Voigt + Ka2 + linear background, deviance, "
           "MS-TRF, 3000 evaluations. (a) uncorrected FWHM; (b) instrument removed in quadrature with "
           "the true Caglioti function (zero in S0, S1, S3, S4). Truth: phase D (ZnO 60 nm, PbS 30 nm; "
           "ZnO(002) in S3/S5: c-axis 150 nm). 'strain-only bias' = Scherrer applied to the exact "
           "sample FWHM, i.e. the error that comes from ignoring microstrain alone (by construction).\n\n",
           "### Signed D errors, median [IQR]\n", fmt(t),
           "\n### Strain-only bias (Scherrer on the exact sample width), per reflection\n", fmt(so),
           "\n### Study-4 WH reference (better of two fits), signed D errors\n", fmt(whs),
           "\n### Scherrer vs WH, absolute % errors (Wilcoxon paired by seed, Holm across the table)\n",
           fmt(cmp_)]
    fig_study6(d, wh, labels, scen_order)
    return d, t, so, cmp_


def fig_study6(d, wh, labels, scen_order):
    ticks = ["S0\nclean", "S1\nhump", "S2\ninstr.", "S3\naniso.", "S4\nasym.", "S5\nall"]
    whb = wh[wh.kind == "WH best"]
    panels = [("ZnO", [("ZnO(002)", figures.S2), ("ZnO(101)", "#f4a582")], ["ZnO_002", "ZnO"]),
              ("PbS", [("PbS(200)", figures.S2), ("PbS(400)", "#f4a582"),
                       ("PbS(400) + ZnO(103)", figures.INK2)], ["PbS"])]
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 7.0), sharex=True, gridspec_kw={"hspace": 0.42})
    for ax, (phase, refl, whcols) in zip(axes, panels):
        rows = [pd.DataFrame({"group": d[d.label == lab].scenario, "series": lab,
                              "err": d[d.label == lab].D_b_err_pct}) for lab, _ in refl]
        if phase == "ZnO":  # WH comparator for ZnO(002) differs in S3/S5 (00l phase); show the ZnO phase D
            rows.append(pd.DataFrame({"group": whb.scenario, "series": "WH", "err": whb.ZnO}))
        else:
            rows.append(pd.DataFrame({"group": whb.scenario, "series": "WH", "err": whb.PbS}))
        dd = pd.concat(rows)
        series = [(lab, f"Scherrer {lab} (b)", c) for lab, c in refl] + \
                 [("WH", "Whole-pattern WH (study 4, remedied where available)", figures.S1)]
        figures._paired_boxes(ax, dd, scen_order, "err", series, width=0.17)
        ax.axhline(0, color=figures.INK2, lw=0.8)
        ax.set_yscale("symlog", linthresh=10)  # a few failed fits reach -95 % and +1450 %
        figures._headroom(ax, 1.5)
        ax.set_ylabel(f"{phase} D error (%)")
        ax.legend(fontsize=7.5, ncol=2, loc="lower left", bbox_to_anchor=(0, 1.02))
    axes[1].set_xticks(range(len(scen_order)), ticks)
    fig.savefig(os.path.join(FIG, "fig8_scherrer_vs_wh.png"), bbox_inches="tight")
    plt.close(fig)


# ======================================================================= Part B: Study 7
def joint_references():
    """Joint-fit errors from the existing full-study analysis (read only), per condition and seed.

    'joint best' = the model a careful analyst would end with: study 3 MS-TRF; study 5 extended
    model where one exists (E1, E3), the BIC-selected exponent in E4, the base model otherwise.
    """
    s3 = pd.read_csv(os.path.join(FULL, "analysis", "study3.csv"))
    s3 = s3[s3.method == "MS-TRF"].assign(
        condition=lambda x: x.eu_true.map(lambda e: f"Eu {int(round(e * 1000))} meV"),
        eg_err_meV=lambda x: (x.eg_fit - x.eg_true) * 1000,
        eu_err_pct=lambda x: (x.eu_fit - x.eu_true) / x.eu_true * 100, kind="joint best", model="MS-TRF")
    s5 = pd.read_csv(os.path.join(FULL, "analysis", "study5.csv"))
    rows = [s3[["condition", "seed", "eg_err_meV", "eu_err_pct", "kind", "model"]]]
    for scen, g in s5.groupby("scenario", sort=False):
        joint = g[g.fit_type.str.startswith("joint")]
        if scen.startswith("E4"):
            best = joint[joint.bic_selected.astype(bool)]
            base = joint[joint.fit_type == "joint_m0.5"]
        else:
            base = joint[joint.fit_type == "joint_base"]
            best = joint[joint.fit_type == "joint_extended"] if (joint.fit_type == "joint_extended").any() else base
        for kind, x in (("joint best", best), ("joint base", base)):
            rows.append(x.assign(condition=scen, kind=kind, model=x.fit_type)[
                ["condition", "seed", "eg_err_meV", "eu_err_pct", "kind", "model"]])
    return pd.concat(rows, ignore_index=True)


def part_b(md):
    d = pd.read_csv(os.path.join(FULL, "study7.csv"))
    conds = ["Eu 30 meV", "Eu 80 meV", "Eu 150 meV"] + list(pilot.STUDY5)
    d["method"] = d.convention + np.where(d.m == 2.0, " (m = 2)", "")
    d = d.assign(_c=d.condition.map(conds.index)).sort_values(["_c", "m", "convention", "seed"]).drop(columns="_c")
    ref = joint_references()
    ref["method"] = ref.kind + " (" + ref.model + ")"
    allr = pd.concat([d[["condition", "seed", "method", "eg_err_meV", "eu_err_pct"]],
                      ref[["condition", "seed", "method", "eg_err_meV", "eu_err_pct"]]], ignore_index=True)
    allr = allr.assign(_c=allr.condition.map(conds.index)).sort_values(["_c", "method", "seed"]).drop(columns="_c")
    allr["abs_eg"] = allr.eg_err_meV.abs()
    t = _table(allr, ["condition", "method"], {
        "Eg err (meV)": ("eg_err_meV", pct1), "|Eg err| (meV)": ("abs_eg", lambda v: f"{v:.1f}"),
        "Eu err (%)": ("eu_err_pct", pct1)})
    t["Eg defined"] = [f"{int(g.eg_err_meV.notna().sum())}/{len(g)}" for _, g in allr.groupby(["condition", "method"], sort=False)]
    t["Eu defined"] = [f"{int(g.eu_err_pct.notna().sum())}/{len(g)}" for _, g in allr.groupby(["condition", "method"], sort=False)]
    t.to_csv(os.path.join(DST, "study7_errors.csv"), index=False)
    t3 = d[d.convention.str.startswith("T3")]
    t3info = t3.groupby(["condition", "m"], sort=False).agg(
        baseline_used=("baseline_used", lambda s: f"{int((s == True).sum())}/{len(s)}"),  # noqa: E712
        median_segments=("n_segments", "median"), median_tauc_points=("n_points", "median")).reset_index()
    t2info = d[d.convention.str.startswith("T2")].groupby(["condition", "m"], sort=False).n_points \
        .median().rename("T2 median points").reset_index()
    rows = []
    best = ref[ref.kind == "joint best"]
    for cond in conds:
        jb = best[best.condition == cond].set_index("seed")
        for meth, g in d[d.condition == cond].groupby("method", sort=False):
            g = g.set_index("seed")
            for col, lab in (("eg_err_meV", "abs Eg error (meV)"), ("eu_err_pct", "abs Eu error (%)")):
                a_ = g[col].abs()
                b_ = jb[col].abs().reindex(a_.index)
                n, med, p = paired_wilcoxon(a_.values, b_.values)
                rows.append(dict(condition=cond, convention=meth, vs=f"joint best ({jb.model.iloc[0]})",
                                 metric=lab, n=n, median_convention=a_.median(), median_joint=b_.median(),
                                 median_diff=med, p=p))
    w = pd.DataFrame(rows)
    w["p_holm"] = holm(w.p.values)
    w.to_csv(os.path.join(DST, "stats_study7_vs_joint.csv"), index=False)
    md += ["\n## Study 7: further Tauc conventions vs the joint fit\n",
           "T1 = the existing max-slope tangent (unchanged; it reproduces the study-3/5 tangent values "
           "exactly). T2 = fixed-range: straight line through the Tauc points between 20 % and 70 % of "
           "the value at the highest energy, after subtracting the spectrum minimum. T3 = segmented with "
           "baseline: Savitzky-Golay smoothing (window 11, order 2), recursive split into linear segments "
           "(R^2 >= 0.990; split at the point farthest from the end-to-end chord; segments shorter than "
           "10 points are not split further), steepest segment with >= 10 points as the Tauc line, the "
           "segment just below it as baseline, Eg at their crossing (x-intercept without a baseline). "
           "**T2 and T3 are our own implementations inspired by Suram et al. (2016) and Makula et al. "
           "(2018), not reproductions of their procedures.** Urbach energy for every convention: the "
           "existing ln(alpha) window relative to that convention's own Eg. m = 1/2 except E4, where "
           "each convention is run with m = 1/2 and m = 2.\n\n",
           "### Errors, median [IQR]\n", fmt(t),
           "\n### T2 points used and T3 segmentation (medians)\n", fmt(t2info.merge(t3info, on=["condition", "m"])),
           "\n### Each convention vs the joint fit (absolute errors; Wilcoxon paired by seed, Holm across the table)\n",
           fmt(w)]
    fig_study7(d, best, conds)
    return d, t, w


def fig_study7(d, best, conds):
    ticks = ["Eu 30\nmeV", "Eu 80\nmeV", "Eu 150\nmeV", "E0\nclean", "E1\nexciton", "E2\nfringes",
             "E3\nscatter", "E4 indirect\n(m = 2)"]
    # E4: show the conventions with the correct exponent (m = 2); m = 1/2 is in the tables
    dd = d[(d.m == 0.5) | d.condition.str.startswith("E4")]
    dd = dd[~(dd.condition.str.startswith("E4") & (dd.m == 0.5))]
    rows = [pd.DataFrame({"group": dd.condition, "series": dd.convention, "eg": dd.eg_err_meV,
                          "eu": dd.eu_err_pct}),
            pd.DataFrame({"group": best.condition, "series": "joint", "eg": best.eg_err_meV,
                          "eu": best.eu_err_pct})]
    dd = pd.concat(rows)
    series = [("T1 max-slope", "T1 max-slope tangent", figures.S2),
              ("T2 fixed-range", "T2 fixed range (20-70 %)", "#f4a582"),
              ("T3 segmented", "T3 segmented + baseline", figures.INK2),
              ("joint", "Joint fit (best model)", figures.S1)]
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 6.2), sharex=True, gridspec_kw={"hspace": 0.12})
    for ax, col, lab in ((axes[0], "eg", "Eg error (meV)"), (axes[1], "eu", "Urbach energy error (%)")):
        figures._paired_boxes(ax, dd, conds, col, series, width=0.19)
        ax.axhline(0, color=figures.INK2, lw=0.8)
        ax.axvline(2.5, color=figures.GRID, lw=1.2)
        ax.set_yscale("symlog", linthresh=10)
        figures._headroom(ax, 2.0)
        ax.set_ylabel(lab)
    axes[1].set_xticks(range(len(conds)), ticks, fontsize=8)
    axes[0].legend(fontsize=7.5, ncol=2, loc="lower left", bbox_to_anchor=(0, 1.02))
    fig.savefig(os.path.join(FIG, "fig9_tauc_conventions.png"), bbox_inches="tight")
    plt.close(fig)


# ======================================================================= main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="A,B,C")
    a = ap.parse_args()
    os.makedirs(DST, exist_ok=True)
    parts = [s.strip().upper() for s in a.only.split(",")]
    md = ["# Additional studies 6-8: tables\n\n",
          "Wilcoxon signed-rank tests are two-sided and paired by seed; p_holm is Holm-corrected within "
          "each table; median_diff (effect size) is the median of the paired differences "
          "(first minus second).\n"]
    if "A" in parts and os.path.exists(os.path.join(FULL, "study6.csv")):
        part_a(md)
    if "B" in parts and os.path.exists(os.path.join(FULL, "study7.csv")):
        part_b(md)  # noqa: F821  (defined below when Part B is added)
    if "C" in parts and os.path.exists(os.path.join(FULL, "study8.csv")):
        part_c(md)  # noqa: F821
    path = os.path.join(DST, "report_extra.md")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("".join(md))
    print("".join(md))
    print("wrote", path)


if __name__ == "__main__":
    main()
