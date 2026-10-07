"""Summary tables for studies 4 and 5: median [Q1, Q3] per scenario and fit type.

Usage:  python examples/summary.py   (reads results/study4.csv, results/study5.csv)
"""
import os

import pandas as pd

RES = os.path.join(os.path.dirname(__file__), "..", "results")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)


def _miqr(s, fmt):
    s = s.dropna()
    if s.empty:
        return "-"
    q1, med, q3 = s.quantile([0.25, 0.5, 0.75])
    return f"{fmt(med)} [{fmt(q1)}, {fmt(q3)}]"


def _table(d, keys, cols):
    out = []
    for k, g in d.groupby(keys, sort=False):
        row = dict(zip(keys, k if isinstance(k, tuple) else (k,)), n=len(g))
        for name, (col, fmt) in cols.items():
            row[name] = _miqr(g[col], fmt)
        out.append(row)
    return pd.DataFrame(out)


def clean_threshold(d):
    """Largest reduced chi2 of the TRUE parameters on the clean (S0) datasets."""
    s0 = d[d.scenario.str.startswith("S0")]
    return float((s0.chi2_true / (s0.chi2 / s0.chi2_red)).max())


def pct(v):
    return f"{100 * v:+.1f}"


def study4():
    d = pd.read_csv(os.path.join(RES, "study4.csv"))
    d["flagged"] = d.chi2_pvalue < 0.01
    print("\nSTUDY 4  XRD misspecification  (CMA-ES+TRF, 30k evals; signed relative errors in %)")
    print(_table(d, ["scenario", "fit_type"], {
        "ZnO D": ("ZnO_D_rel_err", pct), "PbS D": ("PbS_D_rel_err", pct),
        "ZnO eps": ("ZnO_eps_rel_err", pct), "PbS eps": ("PbS_eps_rel_err", pct),
    }).to_string(index=False))
    t = _table(d, ["scenario", "fit_type"], {
        "ZnO(103) FWHM": ("ZnO(103)_fwhm_rel_err", pct),
        "PbS(400) FWHM": ("PbS(400)_fwhm_rel_err", pct),
        "red. chi2": ("chi2_red", lambda v: f"{v:.3f}"),
        "seconds": ("seconds", lambda v: f"{v:.0f}"),
    })
    t["flagged (p<0.01)"] = [f"{g.flagged.sum()}/{len(g)}"
                            for _, g in d.groupby(["scenario", "fit_type"], sort=False)]
    # Poisson weights 1/max(y,1) (Neyman chi2) put a correct model above 1 at low counts,
    # so also compare against what the true parameters give on the clean data (S0):
    # optimizer-free, unlike the S0 fits themselves
    clean_max = clean_threshold(d)
    t[f"> clean max ({clean_max:.3f})"] = [f"{(g.chi2_red > clean_max).sum()}/{len(g)}"
                                           for _, g in d.groupby(["scenario", "fit_type"], sort=False)]
    print(t.to_string(index=False))


def study5():
    d = pd.read_csv(os.path.join(RES, "study5.csv"))
    d["flagged"] = d.chi2_pvalue < 0.01
    print("\nSTUDY 5  Absorption-edge misspecification  (MS-TRF, 8k evals)")
    t = _table(d, ["scenario", "fit_type"], {
        "Eg err (meV)": ("eg_err_meV", lambda v: f"{v:+.1f}"),
        "Eu err (%)": ("eu_err_pct", lambda v: f"{v:+.1f}"),
        "red. chi2": ("chi2_red", lambda v: f"{v:.2f}"),
        "BIC": ("bic", lambda v: f"{v:.0f}"),
    })
    t["flagged (p<0.01)"] = [f"{g.flagged.sum()}/{g.chi2.notna().sum()}" if g.chi2.notna().any() else "-"
                            for _, g in d.groupby(["scenario", "fit_type"], sort=False)]
    print(t.to_string(index=False))
    e4 = d[d.fit_type == "joint_m2"]
    if len(e4):
        print(f"\nE4: BIC selects m = 2 in {int(e4.bic_selected.astype(bool).sum())}/{len(e4)} seeds")
        both = d[d.scenario.str.startswith("E4") & d.fit_type.str.startswith("joint")]
        dbic = both.pivot(index="seed", columns="fit_type", values="bic")
        print("BIC(m=0.5) - BIC(m=2): median", f"{(dbic['joint_m0.5'] - dbic['joint_m2']).median():.0f}",
              "min", f"{(dbic['joint_m0.5'] - dbic['joint_m2']).min():.0f}")


if __name__ == "__main__":
    study4()
    study5()
