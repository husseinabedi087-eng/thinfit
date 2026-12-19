"""Pilot figures. Usage: python examples/figures.py  (reads results/*.csv)."""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.stats import chi2 as chi2_dist  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from thinfit import synth, run, stream_seeds  # noqa: E402
from thinfit.profiles import pseudo_voigt, ka2_position, KA2_RATIO  # noqa: E402

HERE = os.path.join(os.path.dirname(__file__), "..")
RES, FIG = os.path.join(HERE, "results"), os.path.join(HERE, "figures")
S1, S2, S3 = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
# Set by analyze_full.py for the full study (None: pilot behaviour)
OBJECTIVE = "neyman"       # XRD objective, for labels and fig1
THRESHOLD4 = None          # Monte Carlo misfit threshold for study 4 (objective/dof)
THRESHOLDS5 = None         # {model dim (str): threshold} for study 5 (chi2/dof)
INDEPENDENT_STREAMS = False  # fig1 example: data/optimizer seeds as in results/revision (True) or results/full
FIG1_SEED = 0              # replicate shown in fig1 (fig1_median_case picks the median case)


def _obj():
    return "deviance" if OBJECTIVE == "deviance" else "χ²"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.6, "axes.axisbelow": True, "lines.linewidth": 2,
                     "legend.frameon": False, "savefig.dpi": 300})


def _component(model, row, x):
    x0, h, w, eta = row
    return (pseudo_voigt(x, x0, h, w, eta)
            + pseudo_voigt(x, ka2_position(x0), KA2_RATIO * h, w, eta))


def fig_overlap_example(single_column=False):
    """Study 1 at 1 FWHM, replicate FIG1_SEED, MS-TRF at 15 000 evaluations; returns the fit summary.

    single_column=True: 3.4 in wide layout with all text at 7.5 pt or larger at print size (revision);
    False: the original 5.2 in layout (used for results/full)."""
    data_seed, opt_seed = stream_seeds(FIG1_SEED, INDEPENDENT_STREAMS)
    model, truth, _ = synth.overlap_pair(separation_fwhm=1.0, seed=data_seed, objective_type=OBJECTIVE)
    res = run("MS-TRF", model, 15000, seed=opt_seed)
    x = model.x
    bg = model.simulate(res.x) - sum(_component(model, r, x) for r in model.peak_params(res.x))
    if single_column:
        return _fig_overlap_single_column(model, res, truth, x, bg)
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(5.2, 4.4), sharex=True,
                                  gridspec_kw={"height_ratios": [3, 1], "hspace": 0.08})
    ax.plot(x, model.y, "o", ms=2.5, color="#a3a29d", label="Synthetic data")
    ax.plot(x, model.simulate(res.x), color=INK, lw=1.5, label="Total fit")
    for (lab, col), rf, rt in zip((("PbS(400)", S1), ("ZnO(103)", S2)),
                                  model.peak_params(res.x), model.peak_params(truth)):
        ax.plot(x, bg + _component(model, rf, x), color=col, label=f"{lab} fitted")
        ax.plot(x, bg + _component(model, rt, x), color=col, lw=1, ls=":", label=f"{lab} true")
    ax.set_ylabel("Intensity (counts)")
    ax.legend(fontsize=7.5, ncol=3, loc="lower left", bbox_to_anchor=(0, 1.08))
    chi_fit, chi_true = model.objective(res.x), model.objective(truth)
    ax.set_title(f"Overlap at 1 FWHM: {_obj()} {chi_fit:.1f} (fit) vs {chi_true:.1f} (truth)",
                 fontsize=9, color=INK, loc="left", y=1.0)
    axr.plot(x, model.residuals(res.x), color=INK2, lw=1)
    axr.axhline(0, color=INK2, lw=0.8)
    axr.set_ylabel("Dev. resid." if OBJECTIVE == "deviance" else "Resid. (σ)")
    axr.set_xlabel("2θ (deg)")
    fig.savefig(os.path.join(FIG, "fig1_overlap_example.png"), bbox_inches="tight")
    plt.close(fig)
    errs = {lab: float(rf[2] / rt[2] - 1.0) for lab, rf, rt in
            zip(("PbS(400)", "ZnO(103)"), model.peak_params(res.x), model.peak_params(truth))}
    return dict(seed=int(FIG1_SEED), objective=OBJECTIVE, objective_fit=float(chi_fit),
                objective_true=float(chi_true), fwhm_rel_err=errs, evals_used=int(res.evals))


def _fig_overlap_single_column(model, res, truth, x, bg):
    """Fig. 1 of the revised paper: single column (3.4 in), every text element >= 7.5 pt."""
    rc = {"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
          "legend.fontsize": 7.5}
    with plt.rc_context(rc):
        fig, (ax, axr) = plt.subplots(2, 1, figsize=(3.4, 3.3), sharex=True,
                                      gridspec_kw={"height_ratios": [3, 1], "hspace": 0.1})
        ax.plot(x, model.y, "o", ms=2.0, color="#a3a29d", label="Data")
        ax.plot(x, model.simulate(res.x), color=INK, lw=1.3, label="Total fit")
        for (lab, col), rf, rt in zip((("PbS(400)", S1), ("ZnO(103)", S2)),
                                      model.peak_params(res.x), model.peak_params(truth)):
            ax.plot(x, bg + _component(model, rf, x), color=col, lw=1.5, label=f"{lab} fit")
            ax.plot(x, bg + _component(model, rt, x), color=col, lw=1.2, ls=":", label=f"{lab} true")
        ax.set_ylabel("Counts")
        ax.legend(ncol=3, loc="lower left", bbox_to_anchor=(-0.02, 1.0), handlelength=1.6,
                  columnspacing=0.8, handletextpad=0.4, borderaxespad=0.2)
        axr.plot(x, model.residuals(res.x), color=INK2, lw=0.9)
        axr.axhline(0, color=INK2, lw=0.7)
        axr.set_ylabel("Dev. res.")
        axr.set_xlabel("2θ (deg)")
        fig.align_ylabels((ax, axr))
        fig.savefig(os.path.join(FIG, "fig1_overlap_example.png"), bbox_inches="tight", pad_inches=0.02)
        plt.close(fig)
    chi_fit, chi_true = model.objective(res.x), model.objective(truth)
    errs = {lab: float(rf[2] / rt[2] - 1.0) for lab, rf, rt in
            zip(("PbS(400)", "ZnO(103)"), model.peak_params(res.x), model.peak_params(truth))}
    return dict(seed=int(FIG1_SEED), objective=OBJECTIVE, objective_fit=float(chi_fit),
                objective_true=float(chi_true), fwhm_rel_err=errs, evals_used=int(res.evals),
                layout="single column, 3.4 in, text >= 7.5 pt")


def median_case_seed(study1_csv, method="MS-TRF", sep=1.0):
    """Replicate whose worst-peak FWHM error (max_fwhm_rel_err) is closest to the median over the
    seeds (ties: lower seed). Returns (seed, table of all seeds, median)."""
    d = pd.read_csv(study1_csv)
    g = d[(d.method == method) & (d.separation_fwhm == sep)][["seed", "max_fwhm_rel_err"]].copy()
    med = float(g.max_fwhm_rel_err.median())
    g["dist_to_median"] = (g.max_fwhm_rel_err - med).abs()
    g = g.sort_values(["dist_to_median", "seed"]).reset_index(drop=True)
    return int(g.seed.iloc[0]), g, med


def fig1_median_case(study1_csv):
    """fig1 for the median-case replicate; writes FIG/fig1_overlap_example.json with seed and errors."""
    import json
    global FIG1_SEED
    seed, table, med = median_case_seed(study1_csv)
    FIG1_SEED = seed
    info = fig_overlap_example(single_column=True)
    row = table[table.seed == seed].iloc[0]
    info.update(selection="Study 1, 1 FWHM, MS-TRF 15 000 evals: replicate whose worst-peak FWHM error "
                          "is closest to the median over the seeds (ties: lower seed)",
                independent_streams=bool(INDEPENDENT_STREAMS), n_seeds=int(len(table)),
                median_max_fwhm_rel_err=med, csv_max_fwhm_rel_err=float(row.max_fwhm_rel_err),
                runner_up=dict(seed=int(table.seed.iloc[1]),
                               max_fwhm_rel_err=float(table.max_fwhm_rel_err.iloc[1]),
                               dist_to_median=float(table.dist_to_median.iloc[1])),
                dist_to_median=float(row.dist_to_median))
    with open(os.path.join(FIG, "fig1_overlap_example.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(info, fh, indent=2)
    return info


def fig_study1():
    d = pd.read_csv(os.path.join(RES, "study1.csv"))
    methods = ["MS-TRF", "CMA-ES", "CMA-ES+TRF", "DE", "PSO", "GWO"]
    seps = sorted(d.separation_fwhm.unique())
    fig, axes = plt.subplots(1, len(seps), figsize=(7.2, 2.8), sharey=True)
    idx = np.arange(len(methods))
    for ax, s in zip(axes, seps):
        g = d[d.separation_fwhm == s].groupby("method")
        reach = g.reached_min.mean().reindex(methods) * 100
        rec = g.recovered.mean().reindex(methods) * 100
        ax.bar(idx - 0.2, reach, 0.38, color=S1, label=f"Reached best-known {_obj()} (Δ ≤ 1)")
        ax.bar(idx + 0.2, rec, 0.38, color=S2, label="Recovered truth (FWHM ±5 %, 2θ ±0.02°)")
        ax.set_xticks(idx, methods, rotation=45, ha="right")
        ax.set_title(f"Separation = {s:g} FWHM", fontsize=9, loc="left", color=INK)
        ax.set_ylim(0, 105)
    axes[0].set_ylabel("Runs (%)")
    axes[0].legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(1.6, 1.38), ncol=2)
    fig.savefig(os.path.join(FIG, "fig2_study1_success.png"), bbox_inches="tight")
    plt.close(fig)


def fig_study3():
    e = pd.read_csv(os.path.join(RES, "study3.csv"))
    e["eg_err_meV"] = (e.eg_fit - e.eg_true) * 1000
    e["eu_err_pct"] = (e.eu_fit - e.eu_true) / e.eu_true * 100
    e = e[e.method.isin(["Tangent (conventional)", "MS-TRF"])]
    e["group"] = e.method.map({"Tangent (conventional)": "Tangent", "MS-TRF": "Joint fit"})
    eus = sorted(e.eu_true.unique())
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw={"wspace": 0.38})
    for ax, col, lab in ((a1, "eg_err_meV", "Eg error (meV)"), (a2, "eu_err_pct", "Urbach energy error (%)")):
        for j, (grp, c) in enumerate((("Tangent", S2), ("Joint fit", S1))):
            data = [e[(e.eu_true == u) & (e.group == grp)][col].dropna().values for u in eus]
            pos = np.arange(len(eus)) + (j - 0.5) * 0.36
            bp = ax.boxplot(data, positions=pos, widths=0.3, patch_artist=True, showfliers=True,
                            medianprops={"color": INK, "lw": 1.2},
                            flierprops={"ms": 3, "mec": c})
            for b in bp["boxes"]:
                b.set(facecolor=c, edgecolor=c, alpha=0.85)
            ax.plot([], [], "s", color=c, label=grp)
        ax.axhline(0, color=INK2, lw=0.8)
        ax.set_xticks(range(len(eus)), [f"Eu = {u * 1000:.0f}\nmeV" for u in eus])
        ax.set_ylabel(lab)
    a2.set_yscale("symlog", linthresh=10)
    a1.legend(fontsize=7.5, ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0))
    fig.savefig(os.path.join(FIG, "fig3_study3_edge.png"), bbox_inches="tight")
    plt.close(fig)


def fig_study2():
    path = os.path.join(RES, "study2.csv")
    if not os.path.exists(path):
        return
    d = pd.read_csv(path)
    methods = ["MS-TRF", "CMA-ES", "CMA-ES+TRF", "DE", "PSO", "GWO"]
    wms = [("free", "Free widths"), ("shared_eta", "Shared η"), ("wh", "Williamson–Hall")]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8), sharey=True)
    idx = np.arange(len(methods))
    for ax, (wm, title) in zip(axes, wms):
        sub = d[d.width_model == wm]
        dim = int(sub.dim.iloc[0])
        g = sub.groupby("method")
        ax.bar(idx - 0.2, g.reached_min.mean().reindex(methods) * 100, 0.38, color=S1,
               label=f"Reached best-known {_obj()} (Δ ≤ 1)")
        ax.bar(idx + 0.2, g.recovered.mean().reindex(methods) * 100, 0.38,
               color=S2, label="Recovered all 14 peaks (FWHM ±5 %, 2θ ±0.02°)")
        ax.set_xticks(idx, methods, rotation=45, ha="right")
        ax.set_title(f"{title} ({dim}-D)", fontsize=9, loc="left", color=INK)
        ax.set_ylim(0, 105)
    axes[0].set_ylabel("Runs (%)")
    axes[0].legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(1.6, 1.38), ncol=2)
    fig.savefig(os.path.join(FIG, "fig4_study2_fullpattern.png"), bbox_inches="tight")
    plt.close(fig)


def _paired_boxes(ax, d, groups, col, series, scale=1.0, width=0.3):
    """Boxes per x-group, one per series (key, label, colour); missing series leave a gap."""
    n = len(series)
    for j, (key, lab, c) in enumerate(series):
        pos = np.arange(len(groups)) + (j - (n - 1) / 2) * (width + 0.04)
        data = [d[(d.group == g) & (d.series == key)][col].dropna().values * scale for g in groups]
        keep = [k for k, v in enumerate(data) if len(v)]
        ax.plot([], [], "s", color=c, label=lab)
        if not keep:  # nothing finite in any group (e.g. Eu undefined for every seed)
            continue
        bp = ax.boxplot([data[k] for k in keep], positions=pos[keep], widths=width,
                        patch_artist=True, medianprops={"color": INK, "lw": 1.2},
                        flierprops={"ms": 3, "mec": c})
        for b in bp["boxes"]:
            b.set(facecolor=c, edgecolor=c, alpha=0.85)
    ax.set_xlim(-0.6, len(groups) - 0.4)


def _headroom(ax, factor=3.0):
    """Symlog axes: leave room so boxes at the extremes are not clipped by the frame."""
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo * factor if lo < -10 else lo, hi * factor if hi > 10 else hi)


def fig_study4():
    path = os.path.join(RES, "study4.csv")
    if not os.path.exists(path):
        return
    d = pd.read_csv(path).rename(columns={"scenario": "group", "fit_type": "series"})
    groups = list(dict.fromkeys(d.group))
    short = {"S0 clean": "S0\nclean", "S1 hump": "S1\nhump", "S2 instrument": "S2\ninstr.",
             "S3 anisotropy": "S3\naniso.", "S4 asymmetry": "S4\nasym.", "S5 combined": "S5\nall"}
    ticks = [short.get(g, g) for g in groups]
    series = [("naive", "Naive WH model", S2), ("remedy", "Remedied WH model", S1)]
    panels = [("ZnO_D_rel_err", "ZnO D error (%)"), ("PbS_D_rel_err", "PbS D error (%)"),
              ("ZnO_eps_rel_err", "ZnO ε error (%)"), ("PbS_eps_rel_err", "PbS ε error (%)"),
              ("ZnO(103)_fwhm_rel_err", "ZnO(103) sample\nFWHM error (%)"),
              ("PbS(400)_fwhm_rel_err", "PbS(400) sample\nFWHM error (%)")]
    fig, axes = plt.subplots(4, 2, figsize=(7.2, 8.4), sharex=True,
                             gridspec_kw={"hspace": 0.18, "wspace": 0.42})
    for ax, (col, lab) in zip(axes.flat, panels):
        _paired_boxes(ax, d, groups, col, series, scale=100)
        ax.axhline(0, color=INK2, lw=0.8)
        if (d[col].abs() * 100).max() > 50:  # symlog only where errors span decades
            ax.set_yscale("symlog", linthresh=10)
            _headroom(ax)
        ax.set_ylabel(lab)
    s3 = d[(d.group == "S3 anisotropy") & (d.series == "naive")]
    at_bound = int((s3.ZnO_D_fit >= 499.9).sum())
    if at_bound:
        k = groups.index("S3 anisotropy")
        axes[0, 0].annotate(f"D at 500 nm\nbound ({at_bound}/{len(s3)})", (k - 0.17, 733),
                            xytext=(k + 0.25, 60), fontsize=7, color=INK2, ha="left",
                            arrowprops={"arrowstyle": "-", "color": INK2, "lw": 0.6})
    ax = axes[3, 0]
    _paired_boxes(ax, d, groups, "chi2_red", series)
    if THRESHOLD4 is not None:  # full study: Monte Carlo 99th percentile on clean data
        thr, text = THRESHOLD4, f"misfit threshold {THRESHOLD4:.3f} (99th pct., clean data)"
    else:  # pilot: largest value of the TRUE parameters on the clean datasets
        s0 = d[d.group.str.startswith("S0")]
        thr = float((s0.chi2_true / (s0.chi2 / s0.chi2_red)).max())
        text = f"clean data, true parameters: max {thr:.2f}"
    ax.axhline(thr, color=INK2, lw=0.8, ls="--")
    ax.text(-0.55, thr + 0.08, text, fontsize=7, color=INK2, ha="left", va="bottom")
    ax.set_ylim(0.8, None)
    deviance = "objective_type" in d and (d.objective_type == "deviance").all()
    ax.set_ylabel("Deviance / dof" if deviance else "Reduced χ²")
    axes[3, 1].axis("off")
    axes[3, 0].set_xticks(range(len(groups)), ticks, fontsize=8)
    axes[2, 1].tick_params(labelbottom=True)
    axes[2, 1].set_xticks(range(len(groups)), ticks, fontsize=8)
    axes[0, 0].legend(fontsize=7.5, ncol=2, loc="lower left", bbox_to_anchor=(0, 1.02))
    fig.savefig(os.path.join(FIG, "fig5_study4_xrd_misspec.png"), bbox_inches="tight")
    plt.close(fig)


def fig_study5():
    path = os.path.join(RES, "study5.csv")
    if not os.path.exists(path):
        return
    d = pd.read_csv(path).rename(columns={"scenario": "group"})
    # E4 has no "extended" model; the m = 2 fit plays that role (correct exponent)
    d["series"] = d.fit_type.replace({"joint_m0.5": "joint_base", "joint_m2": "joint_extended"})
    groups = list(dict.fromkeys(d.group))
    series = [("tangent", "Tangent (m = 1/2)", S2), ("tangent_m2", "Tangent (m = 2, E4)", INK2),
              ("joint_base", "Joint, base model", S1),
              ("joint_extended", "Joint, extended model (E4: m = 2)", S3)]
    series = [s for s in series if s[0] in set(d.series)]
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 7.0), sharex=True, gridspec_kw={"hspace": 0.15})
    for ax, col, lab in ((axes[0], "eg_err_meV", "Eg error (meV)"),
                         (axes[1], "eu_err_pct", "Urbach energy error (%)")):
        _paired_boxes(ax, d, groups, col, series, width=0.18)
        ax.axhline(0, color=INK2, lw=0.8)
        ax.set_yscale("symlog", linthresh=10)
        _headroom(ax)
        ax.set_ylabel(lab)
    ax = axes[2]
    _paired_boxes(ax, d, groups, "chi2_red", [s for s in series if not s[0].startswith("tangent")],
                  width=0.24)
    ax.axhline(1, color=INK2, lw=0.8)
    if THRESHOLDS5:  # full study: Monte Carlo 99th percentiles (4-7 parameter models)
        lo, hi = min(THRESHOLDS5.values()), max(THRESHOLDS5.values())
        thr, text = lo, f"misfit threshold {lo:.2f}-{hi:.2f} (99th pct., clean data)"
    else:
        dof = int(round((d.chi2 / d.chi2_red).dropna().iloc[0]))
        thr = chi2_dist.isf(0.01, dof) / dof
        text = f"p = 0.01 ({thr:.2f})"
    ax.axhline(thr, color=INK2, lw=0.8, ls="--")
    ax.text(-0.55, thr, text, fontsize=7, color=INK2, va="bottom")
    ax.set_yscale("log")
    ax.set_yticks([1, 2, 5, 10], ["1", "2", "5", "10"])
    ax.minorticks_off()
    ax.set_ylabel("Reduced χ²")
    sel = d[d.fit_type == "joint_m2"].bic_selected.astype(bool)
    if len(sel):
        ax.set_xticks(range(len(groups)),
                      [g.replace(" ", "\n", 1) + (f"\nBIC picks m = 2\nin {sel.sum()}/{len(sel)}"
                                                  if g.startswith("E4") else "") for g in groups])
    axes[0].legend(fontsize=7.5, ncol=2, loc="lower left", bbox_to_anchor=(0, 1.02))
    fig.savefig(os.path.join(FIG, "fig6_study5_edge_misspec.png"), bbox_inches="tight")
    plt.close(fig)


def fig_budget_sweep():
    """Study 2 at 10k / 30k / 60k evaluations (written by analyze_full.py as study2_sweep.csv)."""
    path = os.path.join(RES, "study2_sweep.csv")
    if not os.path.exists(path):
        return
    d = pd.read_csv(path)
    methods = ["MS-TRF", "CMA-ES", "CMA-ES+TRF", "DE", "PSO", "GWO"]
    colors = dict(zip(methods, [S1, "#7fb2ee", S3, S2, "#f4a582", INK2]))
    wms = [("free", "Free widths"), ("shared_eta", "Shared η"), ("wh", "Williamson–Hall")]
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.6), sharex=True, sharey="row",
                             gridspec_kw={"hspace": 0.2})
    markers = dict(zip(methods, "osD^vx"))
    span = (d.budget.max() - d.budget.min()) / 1000 or 1.0
    for j, (wm, title) in enumerate(wms):
        sub = d[d.width_model == wm]
        for i, m in enumerate(methods):
            g = sub[sub.method == m].groupby("budget")
            if not len(g):
                continue
            # small sideways offset per method so coinciding lines (0 % or 100 %) stay visible
            b = np.array(sorted(g.groups)) / 1000 + (i - 2.5) * 0.012 * span
            kw = dict(marker=markers[m], ms=3.5, lw=1.2, color=colors[m])
            axes[0, j].plot(b, g.reached_min.mean().values * 100, label=m, **kw)
            axes[1, j].plot(b, g.recovered.mean().values * 100, **kw)
        axes[0, j].set_title(title, fontsize=9, loc="left", color=INK)
        axes[1, j].set_xlabel("Budget (k evaluations)")
        axes[1, j].set_xticks(sorted(d.budget.unique() / 1000))
    axes[0, 0].set_ylabel("Reached best-known\nminimum (%)")
    axes[1, 0].set_ylabel("Recovered all\n14 peaks (%)")
    for ax in axes.flat:
        ax.set_ylim(-5, 105)
    axes[0, 0].legend(fontsize=7.5, ncol=6, loc="lower left", bbox_to_anchor=(0, 1.12))
    fig.savefig(os.path.join(FIG, "fig7_study2_budget.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    if "--new" not in sys.argv:  # --new: only the misspecification figures
        fig_overlap_example()
        fig_study1()
        fig_study3()
        fig_study2()
    fig_study4()
    fig_study5()
    print("figures written to", FIG)
