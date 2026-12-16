"""Old (results/full) vs new (results/revision) value of every number quoted in manuscript v1.

Each quantity is computed the same way from both result sets, so the old column can be checked
against the submitted text and the new column replaces it. Writes
results/revision/analysis/rerun_compare.csv (id, section, quantity, old, new) and prints it.

Usage: python examples/rerun_compare.py [--old results/full] [--new results/revision]
"""
import argparse
import json
import os

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DPG = ["DE", "PSO", "GWO"]


class R:
    """One result set: raw CSVs in base/, analysis tables in base/analysis(+_extra)/."""

    def __init__(self, base):
        self.base = base

    def raw(self, name):
        return pd.read_csv(os.path.join(self.base, name))

    def an(self, name):
        for sub in ("analysis", "analysis_extra"):
            p = os.path.join(self.base, sub, name)
            if os.path.exists(p):
                return pd.read_csv(p)
        raise FileNotFoundError(name)


def frac(s):
    return f"{int(s.sum())}/{len(s)}"


def pct(v, nd=1):
    return f"{v * 100:+.{nd}f}"


def miqr(v, scale=100.0, nd=1, sign=True):
    v = np.asarray(v, float) * scale
    q1, m, q3 = np.nanpercentile(v, [25, 50, 75])
    f = f"{{:{'+' if sign else ''}.{nd}f}}"
    return f"{f.format(m)} [{f.format(q1)}, {f.format(q3)}]"


def rng_(vals, f="{:.0f}"):
    vals = list(vals)
    lo, hi = min(vals), max(vals)
    return f.format(lo) if lo == hi else f"{f.format(lo)}-{f.format(hi)}"


def study1(r):
    d = r.an("study1.csv")
    out = {}
    ms = d[d.method == "MS-TRF"]
    out["A.ms_reached"] = frac(ms.reached_min)
    out["A.ms_below_truth"] = frac(ms.chi2 < ms.chi2_true)
    seps = sorted(d.separation_fwhm.unique())
    out["A.ms_worst_fwhm_med"] = " / ".join(f"{ms[ms.separation_fwhm == s].max_fwhm_rel_err.median() * 100:.1f}%" for s in seps)
    out["A.ms_recovered"] = " / ".join(frac(ms[ms.separation_fwhm == s].recovered) for s in seps)
    out["A.ms_reached_per_sep"] = " / ".join(frac(ms[ms.separation_fwhm == s].reached_min) for s in seps)
    if (~ms.reached_min).any():
        miss = ms[~ms.reached_min]
        out["A.ms_misses"] = "; ".join(f"sep {a.separation_fwhm}, seed {a.seed}: delta {a.delta_chi2:.2f}"
                                       for a in miss.itertuples())
    else:
        out["A.ms_misses"] = "none"
    f1 = d[(d.separation_fwhm == 1.0) & (d.seed == 0) & (d.method == "MS-TRF")].iloc[0]
    out["A.fig1_dev_fit_vs_true"] = f"{f1.chi2:.1f} vs {f1.chi2_true:.1f}"
    fr = r.an("stats_study1_friedman.csv")
    fr = fr[fr.metric == "delta_chi2"]
    out["A.friedman_p_max"] = f"{fr.p.max():.1e}"
    for m in ("CMA-ES", "CMA-ES+TRF", "PSO", "DE", "GWO"):
        g = d[d.method == m].groupby("separation_fwhm").reached_min.sum()
        out[f"A.reached_range_{m}"] = rng_(g.values) + "/30 (" + ", ".join(f"{int(v)}" for v in g.values) + ")"
    de2 = d[(d.method == "DE") & (d.separation_fwhm == 2.0)]
    out["A.DE_2fwhm_recovered_reached"] = f"recovered {frac(de2.recovered)}, reached {frac(de2.reached_min)}"
    s05 = d[d.separation_fwhm == 0.5].groupby("method").recovered.sum()
    out["A.recovered_0.5_any_method"] = ", ".join(f"{m} {int(v)}/30" for m, v in s05.items() if v > 0) or "none"
    return out


def study2(r):
    d = r.an("study2.csv")
    sw = r.an("study2_sweep.csv")
    out = {}
    ms = d[d.method == "MS-TRF"]
    wms = ["free", "shared_eta", "wh"]
    out["B.ms_reached_30k"] = " / ".join(frac(ms[ms.width_model == w].reached_min) for w in wms)
    out["B.ms_worst_fwhm_med"] = " / ".join(f"{ms[ms.width_model == w].max_fwhm_rel_err.median() * 100:.2f}%" for w in wms)
    out["B.ms_recovered"] = " / ".join(frac(ms[ms.width_model == w].recovered) for w in wms)
    wh = ms[ms.width_model == "wh"]
    out["B.wh_abs_err_ZnO_D/PbS_D/ZnO_eps/PbS_eps"] = " / ".join(
        f"{(wh[f'{p}_fit'] / wh[f'{p}_true'] - 1).abs().median() * 100:.1f}%"
        for p in ("ZnO_D", "PbS_D", "ZnO_eps", "PbS_eps"))
    msw = sw[sw.method == "MS-TRF"]
    out["C.ms_reached_sweep"] = frac(msw.reached_min) + " (" + ", ".join(
        f"{b // 1000}k {w}: {frac(g.reached_min)}" for (b, w), g in msw.groupby(["budget", "width_model"])
        if not g.reached_min.all()) + ")"
    out["C.ms_reached_10k"] = frac(msw[msw.budget == 10000].reached_min)
    dpg = sw[sw.method.isin(DPG)]
    out["C.DPG_reached_max_cell"] = f"{int(dpg.groupby(['budget', 'width_model', 'method']).reached_min.sum().max())}/30"
    d30 = d[d.method.isin(DPG)]
    for m in DPG:
        g = d30[d30.method == m].groupby("width_model")
        out[f"C.median_delta_30k_{m}"] = ", ".join(f"{w} {v:.2g}" for w, v in g.delta_chi2.median().items())
    out["C.DPG_worst_fwhm_med_30k"] = rng_(d30.groupby(["method", "width_model"]).max_fwhm_rel_err.median() * 100) + "%"
    for m in ("CMA-ES", "CMA-ES+TRF"):
        g = sw[sw.method == m]
        out[f"C.{m}_reached_pct_10/30/60k"] = "; ".join(
            f"{w}: " + ", ".join(f"{g[(g.width_model == w) & (g.budget == b)].reached_min.mean() * 100:.0f}%"
                                 for b in (10000, 30000, 60000)) for w in ("wh", "shared_eta", "free"))
    hy = d[d.method == "CMA-ES+TRF"]
    out["C.hybrid_reached_30k_free/shared/wh"] = " / ".join(frac(hy[hy.width_model == w].reached_min) for w in wms)
    w = r.an("stats_study2_wilcoxon.csv")
    w = w[(w.metric == "delta_chi2") & (((w.a == "CMA-ES+TRF") & (w.b == "MS-TRF")) | ((w.a == "MS-TRF") & (w.b == "CMA-ES+TRF")))]
    out["C.hybrid_vs_ms_holm_p_free/shared/wh"] = " / ".join(f"{w[w.width_model == x].p_holm.iloc[0]:.2g}" for x in wms)
    # did any method beat MS-TRF in a pairwise test (lower delta_chi2 or lower FWHM error, Holm p < 0.05)?
    beats = []
    for st, cond in (("stats_study1_wilcoxon.csv", "separation_fwhm"), ("stats_study2_wilcoxon.csv", "width_model")):
        t = r.an(st)
        for x in t.itertuples():
            if x.p_holm < 0.05 and "MS-TRF" in (x.a, x.b):
                other_better = (x.median_diff > 0) if x.a == "MS-TRF" else (x.median_diff < 0)
                if other_better:
                    beats.append(f"{st[6:12]} {getattr(x, cond)} {x.metric}: {x.b if x.a == 'MS-TRF' else x.a}")
    out["C.methods_beating_ms_trf"] = "; ".join(beats) or "none"
    whd = d[d.width_model == "wh"]
    t_h, t_m = whd[whd.method == "CMA-ES+TRF"].seconds.median(), whd[whd.method == "MS-TRF"].seconds.median()
    out["C.wall_time_wh_hybrid_vs_ms"] = f"{t_h:.1f} s vs {t_m:.1f} s (ratio {t_h / t_m:.2f})"
    return out


def study4(r):
    out = {}
    both = r.an("study4_both_methods.csv")
    both["best"] = both.groupby(["scenario", "fit_type", "seed"]).chi2.transform("min")
    for m in ("MS-TRF", "CMA-ES+TRF"):
        g = both[both.method == m]
        out[f"C.study4_{m}_failures"] = f"{int((g.chi2 - g.best > 1).sum())}/{len(g)}"
    d = r.an("study4.csv")
    flags = r.an("stats_study4_flags.csv")
    for (sc, ft), g in d.groupby(["scenario", "fit_type"], sort=False):
        fl = flags[(flags.scenario == sc) & (flags.fit_type == ft)].iloc[0]
        cells = [miqr(g[c]) for c in ("ZnO_D_rel_err", "PbS_D_rel_err", "ZnO_eps_rel_err", "PbS_eps_rel_err")]
        out[f"T3.{sc} {ft}"] = (" | ".join(cells) + f" | dev/dof {g.chi2_red.median():.3f} | flagged {fl.flagged}"
                                f" | at bound {fl.at_bound}")
    s3 = d[(d.scenario == "S3 anisotropy") & (d.fit_type == "naive")]
    out["D.S3_naive_ZnO103_fwhm_err"] = miqr(s3["ZnO(103)_fwhm_rel_err"])
    nv = r.an("stats_study4_naive_vs_remedy.csv")
    s1 = nv[nv.scenario == "S1 hump"]
    out["D.S1_naive_vs_remedy_holm_p (PbS D, PbS eps)"] = ", ".join(
        f"{s1[s1.metric.str.contains(k)].p_holm.iloc[0]:.1e}" for k in ("PbS D", "PbS eps"))
    return out


def study6(r):
    d = r.raw("study6.csv")
    e = r.an("study6_errors.csv")
    out = {}
    def first(col):
        return col.str.extract(r"^([+-]?[\d.]+)")[0].astype(float)
    # "isolated": every reflection except PbS(400) fitted without its ZnO(103) neighbour
    iso = e[e.label != "PbS(400)"]
    med = first(iso["D err (b) instrument-corrected %"])
    out["E.scherrer_isolated_range"] = f"{med.min():+.1f}% to {med.max():+.1f}%"
    nb = first(e[e.label == "PbS(400)"]["(b) minus strain-only %"])
    out["E.neighbour_extra_bias (PbS(400) alone, (b) minus strain-only)"] = f"{nb.min():+.1f}% to {nb.max():+.1f}%"
    so = r.an("study6_strain_only.csv")
    out["E.strain_only_bias"] = ", ".join(f"{a.label} (D={a.D_true_nm}): {a.median:+.1f}%" for a in so.itertuples())
    bad = d[(d.dev_red > 100) | (d.fwhm_fit <= 0.0201) | d.D_b.isna() | (d.D_b_err_pct.abs() > 500)]
    out["E.failed_fits"] = f"{len(bad)}/900: " + "; ".join(
        f"{a.scenario} {a.peak} {a.variant} seed {a.seed} (dev/dof {a.dev_red:.3g}, FWHM {a.fwhm_fit:.3f})"
        for a in bad.itertuples())
    return out


def study8(r):
    out = {}
    t = r.an("study8_results.csv")
    fr, co = t[t.model == "free pair"], t[t.model != "free pair"]
    out["F.free_recovered_0.5/1/2"] = " / ".join(fr.recovered)
    out["F.free_PbS400_err_0.5/1/2"] = " / ".join(fr["PbS(400) FWHM err %"].str.split(" ").str[0])
    out["F.constrained_PbS/ZnO_err"] = (" / ".join(co["PbS(400) FWHM err %"].str.split(" ").str[0]) + " ; "
                                        + " / ".join(co["ZnO(103) FWHM err %"].str.split(" ").str[0]))
    out["F.recovered_constrained"] = " / ".join(co.recovered)
    cag = r.an("study8_caglioti.csv")
    out["F.caglioti_err_galena/zincite"] = " / ".join(f"{v:+.1f}%" for v in cag.caglioti_error_pct)
    fl = sum(int(x.split("/")[0]) for x in t.flagged)
    out["F.best_pair_fits_flagged"] = f"{fl}/{30 * len(t)}"
    th = r.an("study8_thresholds.csv")
    out["G.study8_thresholds"] = f"{th.threshold.min():.3f}-{th.threshold.max():.3f}"
    w = r.an("stats_study8_free_vs_constrained.csv")
    out["F.free_better_than_constrained"] = "; ".join(
        f"{a.sep_factor} {a.metric.split(' ')[1]}: free {a.median_free:.1f} vs constr. {a.median_constrained:.1f} (p_holm {a.p_holm:.1g})"
        for a in w.itertuples())
    pm = r.an("study8_per_method.csv")
    out["F.per_method_reached"] = "; ".join(f"{a.sep_factor} {a.model[:4]} {a.method}: {a.reached_min}" for a in pm.itertuples())
    return out


def study3(r):
    out = {}
    d = r.an("study3.csv")
    d["err"] = (d.eg_fit - d.eg_true) * 1000
    d["eu_err"] = (d.eu_fit / d.eu_true - 1) * 100
    tan = d[d.method.str.lower().str.startswith("tangent") | (d.method == "Tangent (conventional)")]
    out["G.T1_Eg_med_IQR"] = miqr(tan.err, scale=1.0)
    out["G.T1_Eg_sd (per Eu; T1 does not depend on Eu)"] = ", ".join(
        f"{g.err.std(ddof=1):.1f}" for _, g in tan.groupby("eu_true")) + " meV"
    j = d[d.method == "MS-TRF"]
    out["G.joint_sd_per_Eu"] = ", ".join(f"{eu * 1000:.0f}: {g.err.std(ddof=1):.2f}" for eu, g in j.groupby("eu_true")) + " meV"
    out["G.joint_med_abs_per_Eu"] = ", ".join(f"{eu * 1000:.0f}: {g.err.abs().median():.2f}" for eu, g in j.groupby("eu_true")) + " meV"
    out["G.T1_Eu_err_per_Eu"] = "; ".join(f"{eu * 1000:.0f}: {miqr(g.eu_err, 1.0)}" for eu, g in tan.groupby("eu_true"))
    out["G.joint_Eu_IQR_per_Eu"] = "; ".join(f"{eu * 1000:.0f}: {miqr(g.eu_err, 1.0)}" for eu, g in j.groupby("eu_true"))
    out["G.joint_Eu_min_max_per_Eu"] = "; ".join(f"{eu * 1000:.0f}: {g.eu_err.min():+.1f} to {g.eu_err.max():+.1f}%"
                                                for eu, g in j.groupby("eu_true"))
    st = r.an("stats_study3.csv")
    opt = st[st.a.isin(["MS-TRF", "DE", "CMA-ES"]) & st.b.isin(["MS-TRF", "DE", "CMA-ES"])]
    out["G.optimizers_min_holm_p"] = f"{opt.p_holm.min():.2g}"
    return out


def study5(r):
    out = {}
    d = r.an("study5.csv")
    for (sc, ft), g in d.groupby(["scenario", "fit_type"], sort=False):
        eu = g.eu_err_pct.dropna()
        cell = f"{miqr(g.eg_err_meV, 1.0)} | {miqr(eu, 1.0)}" + (f" ({len(eu)}/30 defined)" if len(eu) < 30 else "")
        if g.chi2_red.notna().any():
            cell += f" | red chi2 {g.chi2_red.median():.2f}"
        out[f"T4.{sc} {ft}"] = cell
    st = r.an("stats_study5.csv")
    e1 = st[(st.scenario == "E1 exciton") & st.metric.str.contains("Eg")]
    out["H.E1_abs_Eg_base_vs_tangent"] = "; ".join(f"{a.a} {a.median_a:.1f} vs {a.b} {a.median_b:.1f} (p_holm {a.p_holm:.2g})"
                                                   for a in e1.itertuples())
    e4 = d[(d.scenario == "E4 indirect") & d.fit_type.isin(["joint_m0.5", "joint_m2"])]
    b = e4.pivot(index="seed", columns="fit_type", values="bic")
    diff = b["joint_m0.5"] - b["joint_m2"]
    out["H.E4_bic_picks_m2"] = f"{int((diff > 0).sum())}/30; BIC(m=1/2) - BIC(m=2) median {diff.median():.0f}, min {diff.min():.0f}"
    for sc, ft, lab in (("E4 indirect", "joint_m2", "E4 joint m=2"), ("E1 exciton", "joint_extended", "E1 joint+exciton")):
        g = d[(d.scenario == sc) & (d.fit_type == ft)]
        out[f"H.{lab}_median_abs_Eg"] = f"{g.eg_err_meV.abs().median():.2f} meV"
    thr = json.load(open(os.path.join(r.base, "thresholds.json")))["study5"]
    j = d[d.chi2_red.notna()].copy()
    j["flag"] = j.chi2_red > j.dim.astype(int).astype(str).map({k: v["threshold"] for k, v in thr.items()})
    ok = j[(j.scenario == "E0 clean") | j.fit_type.isin(["joint_extended", "joint_m2"])]
    bad = j[(j.scenario != "E0 clean") & j.fit_type.isin(["joint_base", "joint_m0.5"])]
    out["H.flags_misspecified_base_E1-E4"] = ", ".join(f"{sc[:2]} {int(g.flag.sum())}/{len(g)}" for sc, g in bad.groupby("scenario"))
    out["H.flags_correctly_specified"] = f"{int(ok.flag.sum())}/{len(ok)}"
    return out


def study7(r):
    out = {}
    e = r.an("study7_errors.csv")
    cl = e[e.condition.str.startswith("Eu") & e.method.str.startswith(("T2", "T3"))]
    med = cl["Eg err (meV)"].str.extract(r"^([+-]?[\d.]+)")[0].astype(float)
    out["I.T2_T3_clean_bias_range"] = f"{med.min():+.1f} to {med.max():+.1f} meV"
    st = r.an("stats_study7_vs_joint.csv")
    eg = st[st.metric.str.contains("Eg")]
    win = eg[(eg.p_holm < 0.05) & (eg.median_joint < eg.median_convention)]
    out["I.joint_beats_convention_Eg"] = f"{len(win)}/{len(eg)} (Holm p < 0.05, smaller |Eg| error)"
    out["I.joint_vs_convention_max_holm_p_Eg"] = f"{eg.p_holm.max():.2g}"
    allw = st[(st.p_holm < 0.05) & (st.median_joint < st.median_convention)]
    out["I.joint_beats_convention_all_comparisons"] = f"{len(allw)}/{len(st)}"
    return out


def thresholds(r):
    t = json.load(open(os.path.join(r.base, "thresholds.json")))
    s4 = t["study4"]
    return {"M.study4_threshold": f"{s4['threshold']:.4f}", "M.clean_dev_per_dof_mean_sd": f"{s4['mean']:.3f} ({s4['sd']:.3f})",
            "M.study5_thresholds_4/5/7": " / ".join(f"{t['study5'][k]['threshold']:.4f}" for k in ("4", "5", "7"))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old", default=os.path.join(ROOT, "results", "full"))
    ap.add_argument("--new", default=os.path.join(ROOT, "results", "revision"))
    a = ap.parse_args()
    rows = []
    for fn in (thresholds, study1, study2, study4, study6, study8, study3, study5, study7):
        o, n = fn(R(a.old)), fn(R(a.new))
        for k in dict.fromkeys(list(o) + list(n)):
            rows.append(dict(id=k, old=o.get(k, ""), new=n.get(k, ""), changed=o.get(k) != n.get(k)))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(a.new, "analysis", "rerun_compare.csv"), index=False)
    for x in t.itertuples():
        print(f"{'*' if x.changed else ' '} {x.id}\n     old: {x.old}\n     new: {x.new}")


if __name__ == "__main__":
    main()
