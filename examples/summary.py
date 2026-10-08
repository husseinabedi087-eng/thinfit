"""Summary tables for studies 4 and 5: median [Q1, Q3] per scenario and fit type.

Usage:  python examples/summary.py   (reads results/study4.csv, results/study5.csv)
analyze_full.py calls study4/study5 with Monte Carlo thresholds for the full study.
"""
import os

import pandas as pd

RES = os.path.join(os.path.dirname(__file__), "..", "results")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
SIZE_BOUNDS = (3.0, 500.0)    # nm, XRDModel.size_bounds
STRAIN_BOUNDS = (0.0, 0.01)   # XRDModel.strain_bounds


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


def _rate(d, keys, mask):
    return [f"{int(mask[g.index].sum())}/{len(g)}" for _, g in d.groupby(keys, sort=False)]


def clean_threshold(d):
    """Pilot only: largest reduced chi2 of the TRUE parameters on the clean (S0) datasets."""
    s0 = d[d.scenario.str.startswith("S0")]
    return float((s0.chi2_true / (s0.chi2 / s0.chi2_red)).max())


def at_bound(d, rel=1e-6):
    """Rows where any fitted D or eps of the WH phases sits on its bound."""
    hit = pd.Series(False, index=d.index)
    for col in ("ZnO_D_fit", "PbS_D_fit", "ZnO00l_D_fit"):
        if col in d:
            v = d[col]
            hit |= (v >= SIZE_BOUNDS[1] * (1 - rel)) | (v <= SIZE_BOUNDS[0] * (1 + rel))
    for col in ("ZnO_eps_fit", "PbS_eps_fit", "ZnO00l_eps_fit"):
        if col in d:
            v = d[col]
            hit |= (v >= STRAIN_BOUNDS[1] * (1 - rel)) | (v <= STRAIN_BOUNDS[0] + 1e-12)
    return hit


def pct(v):
    return f"{100 * v:+.1f}"


def study4(threshold=None, title="CMA-ES+TRF, 30k evals"):
    """threshold: Monte Carlo misfit threshold for objective/dof (None: pilot rules)."""
    d = pd.read_csv(os.path.join(RES, "study4.csv"))
    keys = ["scenario", "fit_type"]
    obj = "deviance/dof" if "objective_type" in d and (d.objective_type == "deviance").all() else "red. chi2"
    print(f"\nSTUDY 4  XRD misspecification  ({title}; signed relative errors in %)")
    print(_table(d, keys, {
        "ZnO D": ("ZnO_D_rel_err", pct), "PbS D": ("PbS_D_rel_err", pct),
        "ZnO eps": ("ZnO_eps_rel_err", pct), "PbS eps": ("PbS_eps_rel_err", pct),
    }).to_string(index=False))
    t = _table(d, keys, {
        "ZnO(103) FWHM": ("ZnO(103)_fwhm_rel_err", pct),
        "PbS(400) FWHM": ("PbS(400)_fwhm_rel_err", pct),
        obj: ("chi2_red", lambda v: f"{v:.3f}"),
        "seconds": ("seconds", lambda v: f"{v:.0f}"),
    })
    if threshold is None:
        t["flagged (p<0.01)"] = _rate(d, keys, d.chi2_pvalue < 0.01)
        clean_max = clean_threshold(d)
        t[f"> clean max ({clean_max:.3f})"] = _rate(d, keys, d.chi2_red > clean_max)
    else:
        t[f"flagged (> {threshold:.4f})"] = _rate(d, keys, d.chi2_red > threshold)
        t["D/eps at bound"] = _rate(d, keys, at_bound(d))
        t["D at 500 nm"] = _rate(d, keys, pd.concat(
            [d[c] >= SIZE_BOUNDS[1] * (1 - 1e-6) for c in ("ZnO_D_fit", "PbS_D_fit", "ZnO00l_D_fit")
             if c in d], axis=1).any(axis=1))
    print(t.to_string(index=False))


def study5(thresholds=None):
    """thresholds: {model dim: Monte Carlo chi2/dof threshold} (None: chi2 test p < 0.01)."""
    d = pd.read_csv(os.path.join(RES, "study5.csv"))
    keys = ["scenario", "fit_type"]
    print("\nSTUDY 5  Absorption-edge misspecification  (MS-TRF, 8k evals; tangents have no chi2)")
    t = _table(d, keys, {
        "Eg err (meV)": ("eg_err_meV", lambda v: f"{v:+.1f}"),
        "|Eg err| (meV)": ("abs_eg", lambda v: f"{v:.1f}"),
        "Eu err (%)": ("eu_err_pct", lambda v: f"{v:+.1f}"),
        "red. chi2": ("chi2_red", lambda v: f"{v:.2f}"),
    } if "abs_eg" in d else {
        "Eg err (meV)": ("eg_err_meV", lambda v: f"{v:+.1f}"),
        "Eu err (%)": ("eu_err_pct", lambda v: f"{v:+.1f}"),
        "red. chi2": ("chi2_red", lambda v: f"{v:.2f}"),
        "BIC": ("bic", lambda v: f"{v:.0f}"),
    })
    t["Eu defined"] = [f"{int(g.eu_fit.notna().sum())}/{len(g)}" for _, g in d.groupby(keys, sort=False)]
    if thresholds is None:
        flag = d.chi2_pvalue < 0.01
        label = "flagged (p<0.01)"
    else:
        thr = d.dim.map(lambda k: thresholds.get(str(int(k))) if pd.notna(k) else None)
        flag = d.chi2_red > thr
        label = "flagged (> MC 99 %)"
    t[label] = [f"{int(flag[g.index].sum())}/{int(g.chi2.notna().sum())}" if g.chi2.notna().any() else "-"
                for _, g in d.groupby(keys, sort=False)]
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
