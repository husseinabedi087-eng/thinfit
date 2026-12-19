"""Convergence histories and wall-clock times of the revision runs (Reviewer 2, point 3).

Reads only stored results (results/revision/*.csv, *_details.jsonl.gz, hp/test.csv); no fit is repeated.
Writes
  results/revision/analysis/wallclock.csv      median [IQR] wall time (s) per study, condition and method
  results/revision/analysis/convergence.csv    median and quartiles of the gap to the best-known minimum
                                               against evaluations, per condition and method
  figures/revision/figS_convergence.png        the same as a figure (Study 1 at 1 FWHM; Study 2 at 30k)
Usage: python examples/convergence_wallclock.py [--rev results/revision] [--figures figures/revision]
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import details_io  # noqa: E402

METHODS = ["MS-TRF", "CMA-ES+TRF", "CMA-ES", "DE", "PSO", "GWO"]
GRID = np.unique(np.round(np.logspace(1, np.log10(60000), 60)).astype(int))


def best_known(rev):
    """Lowest objective found on each dataset by any method or budget (HP test fits included)."""
    rows = []
    for part in ("study2_10k", "study2_30k", "study2_60k"):
        d = pd.read_csv(os.path.join(rev, f"{part}.csv"))
        rows.append(d[["width_model", "seed", "chi2"]].rename(columns={"width_model": "cond"}).assign(study="study2"))
    d = pd.read_csv(os.path.join(rev, "study1.csv"))
    rows.append(d[["separation_fwhm", "seed", "chi2"]].rename(columns={"separation_fwhm": "cond"})
                .assign(study="study1"))
    hp = os.path.join(rev, "hp", "test.csv")
    if os.path.exists(hp):
        t = pd.read_csv(hp)
        s1 = t.separation_fwhm.notna()
        rows.append(t[s1][["separation_fwhm", "seed", "chi2"]].rename(columns={"separation_fwhm": "cond"})
                    .assign(study="study1"))
        rows.append(t[~s1][["width_model", "seed", "chi2"]].rename(columns={"width_model": "cond"})
                    .assign(study="study2"))
    b = pd.concat(rows, ignore_index=True)
    b["cond"] = b["cond"].map(lambda v: f"{float(v):g}" if not isinstance(v, str) else v)
    return b.groupby(["study", "cond", "seed"]).chi2.min()


def gap_curves(rev, part, cond_key, study, best):
    recs, _ = details_io.load_details(os.path.join(rev, f"{part}_details.jsonl.gz"))
    out = []
    for r in recs:
        v = r[cond_key]
        cond = f"{float(v):g}" if not isinstance(v, str) else v
        h = np.asarray(r["history"], float)
        if not len(h):
            continue
        fb = best.get((study, cond, r["seed"]), np.nan)
        idx = np.searchsorted(h[:, 0], GRID, side="right") - 1
        g = np.where(idx >= 0, h[np.clip(idx, 0, None), 1] - fb, np.nan)
        g[GRID > r["budget"]] = np.nan
        out.append(pd.DataFrame({"study": study, "part": part, "cond": cond, "method": r["method"],
                                 "seed": r["seed"], "evals": GRID, "gap": g}))
    return pd.concat(out, ignore_index=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rev", default=os.path.join(ROOT, "results", "revision"))
    ap.add_argument("--figures", default=os.path.join(ROOT, "figures", "revision"))
    a = ap.parse_args()
    dst = os.path.join(a.rev, "analysis")
    os.makedirs(dst, exist_ok=True)

    # wall-clock times from the CSVs
    w = []
    for part, keys in (("study1", ["separation_fwhm", "method"]), ("study2_10k", ["width_model", "method"]),
                       ("study2_30k", ["width_model", "method"]), ("study2_60k", ["width_model", "method"]),
                       ("study4", ["fit_type", "method"]), ("study3", ["eu_true", "method"]),
                       ("study5", ["fit_type", "scenario"])):
        p = os.path.join(a.rev, f"{part}.csv")
        if not os.path.exists(p):
            continue
        d = pd.read_csv(p)
        for (c, m), g in d.groupby(keys):
            s = g.seconds.dropna()
            if len(s):
                w.append(dict(part=part, condition=c, method=m, n=len(s), median_s=round(s.median(), 2),
                              q1_s=round(s.quantile(.25), 2), q3_s=round(s.quantile(.75), 2)))
    pd.DataFrame(w).to_csv(os.path.join(dst, "wallclock.csv"), index=False, lineterminator="\n")

    best = best_known(a.rev)
    curves = pd.concat([gap_curves(a.rev, "study1", "separation_fwhm", "study1", best),
                        gap_curves(a.rev, "study2_30k", "width_model", "study2", best)], ignore_index=True)
    curves["gap"] = curves["gap"].clip(lower=0)
    summ = (curves.groupby(["part", "cond", "method", "evals"]).gap
            .agg(median="median", q1=lambda s: s.quantile(.25), q3=lambda s: s.quantile(.75), n="count")
            .reset_index())
    summ.to_csv(os.path.join(dst, "convergence.csv"), index=False, lineterminator="\n")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import figures as F  # house style
    panels = [("study1", "1", "(a) Study 1, pair at 1 FWHM, 15k"), ("study2_30k", "free", "(b) Study 2, free widths, 30k"),
              ("study2_30k", "shared_eta", "(c) Study 2, shared η, 30k"), ("study2_30k", "wh", "(d) Study 2, WH, 30k")]
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.0), sharex=True, constrained_layout=True)
    colors = dict(zip(METHODS, plt.rcParams["axes.prop_cycle"].by_key()["color"]))
    for ax, (part, cond, title) in zip(axes.ravel(), panels):
        s = summ[(summ.part == part) & (summ.cond == cond)]
        for m in METHODS:
            t = s[s.method == m]
            if t.empty:
                continue
            ax.plot(t.evals, t["median"] + 1e-3, color=colors[m], lw=1.4, label=m)
            ax.fill_between(t.evals, t.q1 + 1e-3, t.q3 + 1e-3, color=colors[m], alpha=0.15, lw=0)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.axhline(1 + 1e-3, color=F.INK2, ls="--", lw=0.8)
        ax.set_title(title, fontsize=9, loc="left", color=F.INK)
    for ax in axes[1]:
        ax.set_xlabel("Evaluations")
    fig.supylabel("Distance from best-known minimum + 10⁻³ (deviance)", fontsize=9)
    h, lab = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, fontsize=7.5, ncol=6, loc="outside upper center", frameon=False)
    os.makedirs(a.figures, exist_ok=True)
    fig.savefig(os.path.join(a.figures, "figS_convergence.png"), dpi=300, bbox_inches="tight")
    print("wrote", dst, a.figures)


if __name__ == "__main__":
    main()
