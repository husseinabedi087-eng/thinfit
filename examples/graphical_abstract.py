"""Graphical abstract and table-of-contents highlight image (JAP revision; Reviewer 2, point 5).

Three failure modes, each drawn from the stored results (no fit is repeated), and the recommended workflow:
  (1) non-identifiable overlap: bootstrap refits of the isolated pair at 0.5 FWHM (uncertainty study, seed 4)
  (2) optimizer failure: median convergence histories, Study 2 WH model at 30,000 evaluations
  (3) model misspecification: Study 4 S2, unmodelled instrument: size bias with an unchanged misfit statistic
Size 8.0139 x 6.2739 in at 300 dpi, the AIP highlight-image size. Writes figures/revision/graphical_abstract.{png,tif,jpg}.
Usage: python examples/graphical_abstract.py [--out figures/revision]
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
import figures as F  # noqa: E402  (house style: rcParams, inks, series colours)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

REV = os.path.join(ROOT, "results", "revision")
W, H = 8.0139, 6.2739
SEP, SEED = "0.5", "4"
METHODS = [("MS-TRF", F.S1), ("CMA-ES+TRF", F.S3), ("PSO", "#8a63d2"), ("DE", F.S2), ("GWO", F.INK2)]


def signed(v):
    """Percentage with a typographic minus sign (U+2212)."""
    return f"{v:+.1f}%".replace("-", "\u2212")


def bootstrap_widths():
    recs, _ = details_io.load_details(os.path.join(REV, "uncertainty", "s1_boot.jsonl.gz"))
    out = []
    for r in recs:
        if str(r["sep"]) == SEP and str(r["seed"]) == SEED:
            pk = sorted(r["peaks"], key=lambda p: p[0])  # low angle = PbS(400)
            out.append((pk[0][2], pk[1][2]))
    return np.array(out)


def s2_instrument():
    d = pd.read_csv(os.path.join(REV, "study4.csv"))
    d = d[d.scenario == "S2 instrument"]
    best = d.loc[d.groupby(["fit_type", "seed"]).chi2.idxmin()]
    g = best.groupby("fit_type")
    return (100 * g.ZnO_D_rel_err.median()).to_dict(), g.chi2_red.median().to_dict()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(ROOT, "figures", "revision"))
    a = ap.parse_args()
    bw = bootstrap_widths()
    conv = pd.read_csv(os.path.join(REV, "analysis", "convergence.csv"))
    conv = conv[(conv.part == "study2_30k") & (conv.cond == "wh")]
    derr, dchi = s2_instrument()

    rc = {"font.size": 11, "axes.labelsize": 11, "axes.titlesize": 12, "xtick.labelsize": 10,
          "ytick.labelsize": 10, "legend.fontsize": 9.5}
    with plt.rc_context(rc):
        fig = plt.figure(figsize=(W, H))
        gs = fig.add_gridspec(2, 3, height_ratios=[3.0, 1.0], left=0.095, right=0.98, top=0.80, bottom=0.025,
                              wspace=0.55, hspace=0.62)
        fig.text(0.5, 0.975, "Three ways a thin-film fit can look good and be wrong", ha="center", va="top",
                 fontsize=15, weight="bold", color=F.INK)
        fig.text(0.5, 0.918, "Simulation benchmark of XRD peak and absorption-edge fitting", ha="center",
                 va="top", fontsize=11, color=F.INK2)

        # (1) non-identifiable overlap
        ax = fig.add_subplot(gs[0, 0])
        ax.scatter(bw[:, 0], bw[:, 1], s=9, color=F.S1, alpha=0.55, lw=0)
        ax.plot([0.2], [0.2], "x", color=F.S2, ms=9, mew=2.2)
        ax.annotate("truth", (0.2, 0.2), xytext=(0.5, 0.45), fontsize=10, color=F.INK,
                    arrowprops=dict(arrowstyle="-", color=F.INK2, lw=0.8))
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlim(0.015, 2); ax.set_ylim(0.015, 2)
        ax.set_xlabel("PbS(400) FWHM (°)"); ax.set_ylabel("ZnO(103) FWHM (°)")
        ax.set_title("1  Non-identifiable", loc="left", color=F.INK, weight="bold")
        ax.text(0.03, 0.97, "200 bootstrap refits,\npeaks 0.5 FWHM\napart", transform=ax.transAxes,
                fontsize=9.5, color=F.INK2, va="top")

        # (2) optimizer failure
        ax = fig.add_subplot(gs[0, 1])
        for m, col in METHODS:
            t = conv[conv.method == m]
            ax.plot(t.evals, t["median"] + 1e-3, color=col, lw=2, label=m)
        ax.axhline(1, color=F.INK2, ls="--", lw=0.9)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("Evaluations"); ax.set_ylabel("Distance from minimum")
        ax.set_title("2  Optimizer failure", loc="left", color=F.INK, weight="bold")
        ax.legend(loc="lower left", handlelength=1.2, borderaxespad=0.2, labelspacing=0.25)
        ax.text(0.97, 0.97, "14-peak pattern,\n30 seeds", transform=ax.transAxes, ha="right", va="top",
                fontsize=9.5, color=F.INK2)

        # (3) model misspecification
        ax = fig.add_subplot(gs[0, 2])
        vals = [derr["naive"], derr["remedy"]]
        ax.bar([0, 1], vals, width=0.72, color=[F.S2, F.S1])
        ax.axhline(0, color=F.INK2, lw=0.9)
        ax.set_xticks([0, 1], ["no instrument\nterm", "instrument\nfrom standard"])
        ax.set_ylabel("ZnO size error (%)")
        ax.set_ylim(-14, 7)
        ax.set_yticks([-12, -8, -4, 0])
        ax.text(0, vals[0] / 2, signed(vals[0]), ha="center", va="center", fontsize=10.5, color="white",
                weight="bold")
        ax.text(1, vals[1] - 0.6, signed(vals[1]), ha="center", va="top", fontsize=10.5, color=F.INK)
        ax.set_title("3  Misspecified", loc="left", color=F.INK, weight="bold")
        ax.text(0.5, 0.97, f"misfit statistic\n{dchi['naive']:.3f} vs {dchi['remedy']:.3f}:\nno warning",
                transform=ax.transAxes, ha="center", va="top", fontsize=9.5, color=F.INK2)
        ax.grid(axis="x", visible=False)

        # workflow
        ax = fig.add_subplot(gs[1, :])
        ax.set_axis_off(); ax.set_xlim(0, 5); ax.set_ylim(0, 1)
        steps = ["Fit the whole\npattern; check the\nwidth model", "Instrument from\na standard; state\nthe WH convention",
                 "Multi-start least\nsquares or global\n+ local search", "Profile or\nbootstrap intervals\nfor overlaps",
                 "Calibrated misfit\ntest; check\nbounds"]
        for k, s in enumerate(steps):
            ax.add_patch(FancyBboxPatch((k + 0.06, 0.08), 0.88, 0.84, boxstyle="round,pad=0.0,rounding_size=0.08",
                                        fc="#f3f2ee", ec=F.INK2, lw=0.8))
            ax.text(k + 0.5, 0.5, s, ha="center", va="center", fontsize=9, color=F.INK)
            if k < len(steps) - 1:
                ax.annotate("", xy=(k + 1.06, 0.5), xytext=(k + 0.94, 0.5),
                            arrowprops=dict(arrowstyle="-|>", color=F.INK2, lw=1.2))
        ax.set_title("Recommended workflow", loc="left", color=F.INK, weight="bold", fontsize=12, pad=2)

        os.makedirs(a.out, exist_ok=True)
        base = os.path.join(a.out, "graphical_abstract")
        fig.savefig(base + ".png", dpi=300)
        fig.savefig(base + ".tif", dpi=300, pil_kwargs={"compression": "tiff_lzw"})
        fig.savefig(base + ".jpg", dpi=300, pil_kwargs={"quality": 95})
        plt.close(fig)
    print("wrote", base + ".{png,tif,jpg}", f"({W} x {H} in, 300 dpi)")


if __name__ == "__main__":
    main()
