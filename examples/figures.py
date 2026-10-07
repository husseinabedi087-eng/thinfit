"""Pilot figures. Usage: python examples/figures.py  (reads results/*.csv)."""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from thinfit import synth, run  # noqa: E402
from thinfit.profiles import pseudo_voigt, ka2_position, KA2_RATIO  # noqa: E402

HERE = os.path.join(os.path.dirname(__file__), "..")
RES, FIG = os.path.join(HERE, "results"), os.path.join(HERE, "figures")
S1, S2, S3 = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.6, "axes.axisbelow": True, "lines.linewidth": 2,
                     "legend.frameon": False, "savefig.dpi": 300})


def _component(model, row, x):
    x0, h, w, eta = row
    return (pseudo_voigt(x, x0, h, w, eta)
            + pseudo_voigt(x, ka2_position(x0), KA2_RATIO * h, w, eta))


def fig_overlap_example():
    model, truth, _ = synth.overlap_pair(separation_fwhm=1.0, seed=0)
    res = run("MS-TRF", model, 15000, seed=0)
    x = model.x
    bg = model.simulate(res.x) - sum(_component(model, r, x) for r in model.peak_params(res.x))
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
    ax.set_title(f"Overlap at 1 FWHM: fit χ² = {chi_fit:.1f} vs true χ² = {chi_true:.1f}",
                 fontsize=9, color=INK, loc="left", y=1.0)
    axr.plot(x, model.residuals(res.x), color=INK2, lw=1)
    axr.axhline(0, color=INK2, lw=0.8)
    axr.set_ylabel("Resid. (σ)")
    axr.set_xlabel("2θ (deg)")
    fig.savefig(os.path.join(FIG, "fig1_overlap_example.png"), bbox_inches="tight")
    plt.close(fig)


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
        ax.bar(idx - 0.2, reach, 0.38, color=S1, label="Reached best-known χ² (Δχ² ≤ 1)")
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
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.8))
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
               label="Reached best-known χ² (Δχ² ≤ 1)")
        ax.bar(idx + 0.2, g.recovered.mean().reindex(methods) * 100, 0.38,
               color=S2, label="Recovered all 14 peaks (FWHM ±5 %, 2θ ±0.02°)")
        ax.set_xticks(idx, methods, rotation=45, ha="right")
        ax.set_title(f"{title} ({dim}-D)", fontsize=9, loc="left", color=INK)
        ax.set_ylim(0, 105)
    axes[0].set_ylabel("Runs (%)")
    axes[0].legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(1.6, 1.38), ncol=2)
    fig.savefig(os.path.join(FIG, "fig4_study2_fullpattern.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    fig_overlap_example()
    fig_study1()
    fig_study3()
    fig_study2()
    print("figures written to", FIG)
