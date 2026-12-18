"""Visual-inspection plots of the undoped ZnO films in the Pretoria dataset (no fitting).

Step 3 of the JAP revision (data/measured/README.md). Writes figures/measured/up_undoped_zno_xrd_tauc.png.
Usage: python examples/measured_inspect.py
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import figures  # noqa: E402  (shared style)
import matplotlib.pyplot as plt  # noqa: E402
from xlsx_read import read_xlsx, numeric_block  # noqa: E402

wb = read_xlsx(os.path.join(ROOT, "data/measured/up_zno_er_yb/Ahmed_datasets_2023.xlsx"))
OUT = os.path.join(ROOT, "figures", "measured")
os.makedirs(OUT, exist_ok=True)
ZNO = {"(100)": 31.77, "(002)": 34.42, "(101)": 36.25, "(102)": 47.54, "(110)": 56.60, "(103)": 62.86,
       "(112)": 67.96}
ITO = {"(222)": 30.58, "(400)": 35.45, "(431)": 45.69, "(440)": 51.03, "(622)": 60.67}  # In2O3, Cu Ka


def sorted_xy(sheet, cx, cy):
    x, y = map(np.array, numeric_block(wb[sheet], cx, cy))
    o = np.argsort(x)
    return x[o], y[o]


def marks(ax, cards, color, label, y_frac):
    lo, hi = ax.get_xlim()
    ytop = ax.get_ylim()[1]
    for i, (hkl, pos) in enumerate(cards.items()):
        if lo < pos < hi:
            ax.axvline(pos, color=color, lw=0.7, ls=":", zorder=0)
            ax.text(pos, ytop * y_frac, hkl, color=color, fontsize=6.5, ha="center", va="bottom", rotation=90)
    ax.plot([], [], ls=":", color=color, label=label)


fig = plt.figure(figsize=(7.2, 8.6))
gs = fig.add_gridspec(3, 1, hspace=0.75)

# (a) raw-count scan: undoped ZnO of the Er/Yb series (thesis Table 4.4, glass slide, 600 C)
ax = fig.add_subplot(gs[0])
x, y = sorted_xy("XRD Er and Yb doped", 0, 1)
ax.plot(x, y, color=figures.INK, lw=0.8, label="Undoped ZnO, raw counts (step 0.0508°)")
ax.set_xlim(x.min(), x.max())
ax.set_ylim(0, y.max() * 1.22)
marks(ax, ZNO, figures.S1, "ZnO card (Cu Kα1)", 0.84)
ax.set_ylabel("Counts")
ax.set_title("(a) Sheet 'XRD Er and Yb doped', column ZnO: thesis Table 4.4 film on glass slide",
             fontsize=8.5, loc="left", color=figures.INK)
ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(0, -0.1), ncol=2)

# (b) processed scan of the ITO/glass film (thesis Table 4.1), same film as the UV-Vis below
ax = fig.add_subplot(gs[1])
x, y = sorted_xy("XRD ZnO", 0, 1)
ax.plot(x, y, color=figures.INK, lw=0.6, label="Undoped ZnO on ITO/glass (processed, not integer counts)")
ax.set_xlim(25, x.max())
ax.set_ylim(0, y[(x > 25)].max() * 1.25)
marks(ax, ZNO, figures.S1, "ZnO card", 0.82)
marks(ax, ITO, figures.S2, "ITO (In₂O₃) card", 0.82)
ax.set_ylabel("Intensity (as given)")
ax.set_xlabel("2θ (deg)")
ax.set_title("(b) Sheet 'XRD ZnO': thesis Table 4.1 film on ITO/glass, 600 C",
             fontsize=8.5, loc="left", color=figures.INK)
ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(0, -0.28), ncol=3)

# (c) Tauc plot of the same ITO/glass film; thickness not given, so (A E)^2 (arbitrary units)
ax = fig.add_subplot(gs[2])
lam, A = sorted_xy("UV-Vis ZnO", 0, 1)
E = 1239.84 / lam
t = (A * E) ** 2
ax.plot(E, t / t.max(), color=figures.S1, lw=1.2, label="(A·E)², normalised (∝ (αE)² for a fixed thickness)")
ax.axvline(3.23, color=figures.INK2, lw=0.8, ls="--")
ax.text(3.21, 0.97, "authors' Eg = 3.23 eV \n(thesis Table 4.1) ", fontsize=7, color=figures.INK2, va="top", ha="right")
e_step = 1239.84 / 348.5
ax.annotate("step at 348-349 nm\n(instrument changeover?)", (e_step, 0.235), xytext=(4.25, 0.12), fontsize=7,
            color=figures.INK2, arrowprops={"arrowstyle": "-", "color": figures.INK2, "lw": 0.6})
ax.annotate("shoulder (exciton?)", (3.42, 0.225), xytext=(3.6, 0.42), fontsize=7, color=figures.INK2,
            arrowprops={"arrowstyle": "-", "color": figures.INK2, "lw": 0.6})
ax.set_xlim(2.0, 6.2)
ax.set_xlabel("Photon energy E (eV)")
ax.set_ylabel("(αE)² (arb. units)")
ax.set_title("(c) Sheet 'UV-Vis ZnO' (absorbance, 200-800 nm, 1 nm): same film as (b)",
             fontsize=8.5, loc="left", color=figures.INK)
ax.legend(fontsize=7, loc="lower right")
path = os.path.join(OUT, "up_undoped_zno_xrd_tauc.png")
fig.savefig(path, bbox_inches="tight")
plt.close(fig)
print("wrote", path)
