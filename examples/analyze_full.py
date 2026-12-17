"""Statistics, figures, summary tables and README section for the full study.

Reads the CSVs written by full_study.py and writes
  <in>/analysis/*.csv           enriched data (best-known minimum, best of two optimizers, BIC choice)
  <in>/analysis/stats_*.csv     Wilcoxon signed-rank (paired by seed) and Friedman tests, Holm-corrected
  <in>/analysis/report.md       all tables in one file
  <figures>/fig*.png            every figure, from the full-study data
and replaces the block between the FULL-STUDY markers in README.md (inserted before
"## Known limitations" the first time).

Usage:  python examples/analyze_full.py [--in results/full] [--figures figures/full]
                                        [--readme README.md | --no-readme]
"""
import argparse
import contextlib
import io
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import friedmanchisquare, wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import pilot  # noqa: E402
import figures  # noqa: E402
import summary  # noqa: E402

METHODS = ["MS-TRF", "CMA-ES", "CMA-ES+TRF", "DE", "PSO", "GWO"]
BEGIN, END = "<!-- FULL-STUDY:BEGIN -->", "<!-- FULL-STUDY:END -->"


# ---------------------------------------------------------------- statistics helpers
def holm(p):
    """Holm step-down adjusted p-values (NaN entries are left out and stay NaN)."""
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = np.flatnonzero(~np.isnan(p))
    if not len(ok):
        return out
    order = ok[np.argsort(p[ok])]
    m = len(order)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (m - rank) * p[i]))
        out[i] = running
    return out


CHI2_TIE = 1e-3  # chi2/deviance units: smaller paired differences are optimizer round-off, not a difference


def paired_wilcoxon(a, b, tie_tol=0.0):
    """Two-sided Wilcoxon signed-rank on paired samples; (n pairs, median of a - b, p).

    Differences with |a - b| < tie_tol count as ties (zero) and are dropped by the test, so
    1e-11 round-off between two optimizers that reached the same minimum is not "significant".
    """
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = ~(np.isnan(a) | np.isnan(b))
    diff = a[ok] - b[ok]
    diff[np.abs(diff) < tie_tol] = 0.0
    if len(diff) < 2:
        return len(diff), float(np.median(diff)) if len(diff) else np.nan, np.nan
    if np.count_nonzero(diff) == 0:
        return len(diff), 0.0, 1.0
    try:
        p = float(wilcoxon(diff).pvalue)  # zero_method "wilcox": ties dropped
    except ValueError:
        p = np.nan
    return len(diff), float(np.median(diff)), p


def friedman(wide):
    """Friedman test across columns of `wide` (rows = blocks/seeds; incomplete rows dropped)."""
    w = wide.dropna()
    if w.shape[0] < 2 or w.shape[1] < 3:
        return w.shape[0], np.nan, np.nan
    try:
        r = friedmanchisquare(*[w[c].values for c in w.columns])
        return w.shape[0], float(r.statistic), float(r.pvalue)
    except ValueError:
        return w.shape[0], np.nan, np.nan


HP_BEST = None  # set by main(): extra fits on the same datasets (results/revision/hp/test.csv), or None


def hp_best_known(src):
    """Lowest deviance per dataset from the hyperparameter-study test runs in <src>/hp/test.csv
    (same datasets and seeds as studies 1 and 2), so that the best-known minimum is the lowest
    value ANY fit found, as the paper defines it. Returns {"study1": df, "study2": df} or None."""
    path = os.path.join(src, "hp", "test.csv")
    if not os.path.exists(path):
        return None
    t = pd.read_csv(path)
    s1 = t[t.dataset.str.startswith("s1_")].groupby(["separation_fwhm", "seed"]).chi2.min()
    s2 = t[t.dataset.str.startswith("s2_")].groupby(["width_model", "seed"]).chi2.min()
    return {"study1": s1.rename("chi2_extra").reset_index(), "study2": s2.rename("chi2_extra").reset_index()}


def add_best_known(d, keys, extra=None):
    """delta_chi2 = chi2 - lowest chi2 per dataset over the rows of d (and `extra`, if given:
    a frame with the key columns and chi2_extra, e.g. from hp_best_known)."""
    best = d.groupby(keys).chi2.transform("min")
    if extra is not None:
        e = d[keys].merge(extra, on=keys, how="left").chi2_extra.values
        best = np.fmin(best.values, e)
    d = d.copy()
    d["delta_chi2"] = d.chi2 - best
    d["reached_min"] = d.delta_chi2 <= 1.0
    return d


# ---------------------------------------------------------------- per-study analysis
def method_tests(d, cond, value, label):
    """Friedman across methods + all pairwise Wilcoxon, per condition; Holm within each condition."""
    fr, pw = [], []
    for c, g in d.groupby(cond, sort=False):
        wide = g.pivot_table(index="seed", columns="method", values=value).reindex(columns=METHODS)
        tol = CHI2_TIE if value == "delta_chi2" else 0.0
        if tol:
            wide = wide.where(wide.abs() >= tol, 0.0)  # round-off below the tie tolerance = tie
        n, stat, p = friedman(wide)
        fr.append({cond: c, "metric": label, "n_seeds": n, "chi2_F": stat, "p": p})
        rows = []
        for m1, m2 in itertools.combinations([m for m in METHODS if m in wide], 2):
            n, med, p = paired_wilcoxon(wide[m1], wide[m2], tie_tol=tol)
            rows.append({cond: c, "metric": label, "a": m1, "b": m2, "n": n,
                         "median_a": wide[m1].median(), "median_b": wide[m2].median(),
                         "median_diff": med, "p": p})
        for r, ph in zip(rows, holm([r["p"] for r in rows])):
            r["p_holm"] = ph
        pw += rows
    fr = pd.DataFrame(fr)
    fr["p_holm"] = holm(fr.p.values)  # across conditions and metrics of this study
    return fr, pd.DataFrame(pw)


def _by_method(d, cond, cond_order=None, methods=METHODS):
    """Rows sorted by condition, then in a fixed method order (fits finish in any order)."""
    d = d.assign(_c=d[cond].map((cond_order or sorted(d[cond].unique())).index), _m=d.method.map(methods.index))
    return d.sort_values(["_c", "_m", "seed"], kind="stable").drop(columns=["_c", "_m"]).reset_index(drop=True)


def analyze_study1(src, dst):
    d = add_best_known(pd.read_csv(os.path.join(src, "study1.csv")), ["separation_fwhm", "seed"],
                       HP_BEST and HP_BEST["study1"])
    d.to_csv(os.path.join(dst, "study1.csv"), index=False)
    f1, w1 = method_tests(d, "separation_fwhm", "delta_chi2", "delta_chi2")
    f2, w2 = method_tests(d, "separation_fwhm", "max_fwhm_rel_err", "max_fwhm_rel_err")
    return d, pd.concat([f1, f2]), pd.concat([w1, w2])


def analyze_study2(src, dst):
    parts = []
    for label in ("10k", "30k", "60k"):
        path = os.path.join(src, f"study2_{label}.csv")
        if os.path.exists(path):
            parts.append(pd.read_csv(path))
    sweep = pd.concat(parts, ignore_index=True)
    # best-known minimum per dataset over all methods AND budgets (same data at every budget)
    sweep = add_best_known(sweep, ["width_model", "seed"], HP_BEST and HP_BEST["study2"])
    sweep.to_csv(os.path.join(dst, "study2_sweep.csv"), index=False)
    main_budget = 30000 if (sweep.budget == 30000).any() else int(sweep.budget.median())
    d = sweep[sweep.budget == main_budget].copy()
    d.to_csv(os.path.join(dst, "study2.csv"), index=False)
    f1, w1 = method_tests(d, "width_model", "delta_chi2", "delta_chi2")
    f2, w2 = method_tests(d, "width_model", "max_fwhm_rel_err", "max_fwhm_rel_err")
    budget_table = (sweep.groupby(["width_model", "method", "budget"])
                    .agg(n=("seed", "size"), reached_min=("reached_min", "mean"),
                         recovered=("recovered", "mean"), median_delta_chi2=("delta_chi2", "median"),
                         median_seconds=("seconds", "median")).reset_index())
    return d, pd.concat([f1, f2]), pd.concat([w1, w2]), budget_table


def analyze_study3(src, dst):
    d = pd.read_csv(os.path.join(src, "study3.csv"))
    d.to_csv(os.path.join(dst, "study3.csv"), index=False)
    d["abs_eg_meV"] = (d.eg_fit - d.eg_true).abs() * 1000
    d["abs_eu_pct"] = ((d.eu_fit - d.eu_true) / d.eu_true).abs() * 100
    rows = []
    for eu, g in d.groupby("eu_true"):
        for col in ("abs_eg_meV", "abs_eu_pct"):
            wide = g.pivot_table(index="seed", columns="method", values=col)
            for m1, m2 in itertools.combinations(wide.columns, 2):
                n, med, p = paired_wilcoxon(wide[m1], wide[m2])
                rows.append(dict(eu_true=eu, metric=col, a=m1, b=m2, n=n, median_a=wide[m1].median(),
                                 median_b=wide[m2].median(), median_diff=med, p=p))
    w = pd.DataFrame(rows)
    w["p_holm"] = holm(w.p.values)
    return d, w


def analyze_study4(src, dst):
    raw = pd.read_csv(os.path.join(src, "study4.csv"))
    keys = ["scenario", "fit_type", "seed"]
    raw["chi2_best"] = raw.groupby(keys).chi2.transform("min")
    raw["delta_chi2"] = raw.chi2 - raw.chi2_best
    raw["reached_min"] = raw.delta_chi2 <= 1.0
    # failure rate of CMA-ES+TRF against the better of the two optimizers
    fail = (raw[raw.method == "CMA-ES+TRF"].groupby(["scenario", "fit_type"], sort=False)
            .agg(n=("seed", "size"), failures=("reached_min", lambda s: int((~s).sum())),
                 median_delta_chi2=("delta_chi2", "median"), max_delta_chi2=("delta_chi2", "max"))
            .reset_index())
    fail["failure_rate"] = fail.failures / fail.n
    ms = (raw[raw.method == "MS-TRF"].groupby(["scenario", "fit_type"], sort=False)
          .reached_min.apply(lambda s: int((~s).sum())).rename("ms_trf_failures"))
    fail = fail.merge(ms.reset_index(), on=["scenario", "fit_type"])
    # bias statistics use the lower-chi2 fit of the two per dataset
    best = _ordered(raw.loc[raw.groupby(keys).chi2.idxmin()], list(pilot.STUDY4))
    raw = _ordered(raw, list(pilot.STUDY4))
    fail = _ordered(fail, list(pilot.STUDY4), seed=False)
    best.to_csv(os.path.join(dst, "study4.csv"), index=False)
    raw.to_csv(os.path.join(dst, "study4_both_methods.csv"), index=False)
    cols = {"ZnO_D_rel_err": "ZnO D", "PbS_D_rel_err": "PbS D", "ZnO_eps_rel_err": "ZnO eps",
            "PbS_eps_rel_err": "PbS eps", "ZnO(103)_fwhm_rel_err": "ZnO(103) FWHM",
            "PbS(400)_fwhm_rel_err": "PbS(400) FWHM"}
    rows = []
    for scen, g in best.groupby("scenario", sort=False):
        if set(g.fit_type) != {"naive", "remedy"}:
            continue
        for col, lab in cols.items():
            wide = g.pivot_table(index="seed", columns="fit_type", values=col).abs() * 100
            n, med, p = paired_wilcoxon(wide["naive"], wide["remedy"])
            rows.append(dict(scenario=scen, metric=f"abs {lab} error (%)", n=n,
                             median_naive=wide["naive"].median(), median_remedy=wide["remedy"].median(),
                             median_diff=med, p=p))
    w = pd.DataFrame(rows)
    if len(w):
        w["p_holm"] = holm(w.p.values)
    # the two optimizers on the same datasets
    rows = []
    for (scen, ft), g in raw.groupby(["scenario", "fit_type"], sort=False):
        wide = g.pivot_table(index="seed", columns="method", values="chi2")
        if {"CMA-ES+TRF", "MS-TRF"} <= set(wide.columns):
            n, med, p = paired_wilcoxon(wide["CMA-ES+TRF"], wide["MS-TRF"], tie_tol=CHI2_TIE)
            rows.append(dict(scenario=scen, fit_type=ft, n=n, median_chi2_diff_cma_minus_ms=med, p=p))
    wo = pd.DataFrame(rows)
    if len(wo):
        wo["p_holm"] = holm(wo.p.values)
    return best, fail, w, wo


def _ordered(d, scenarios, seed=True):
    """Rows in the scenario order of the study definition (fits finish in any order)."""
    d = d.assign(_s=d.scenario.map(scenarios.index), _f=d.fit_type)
    cols = ["_s", "_f"] + (["seed"] if seed else [])
    return d.sort_values(cols, kind="stable").drop(columns=["_s", "_f"]).reset_index(drop=True)


def analyze_study5(src, dst):
    d = pd.read_csv(os.path.join(src, "study5.csv"))
    d = pd.DataFrame(pilot.mark_bic_selection(d.to_dict("records")))
    fit_order = ["tangent", "tangent_m2", "joint_base", "joint_extended", "joint_m0.5", "joint_m2"]
    d = d.assign(_s=d.scenario.map(list(pilot.STUDY5).index), _f=d.fit_type.map(fit_order.index))
    d = d.sort_values(["_s", "_f", "seed"], kind="stable").drop(columns=["_s", "_f"]).reset_index(drop=True)
    d["abs_eg"] = d.eg_err_meV.abs()
    d.to_csv(os.path.join(dst, "study5.csv"), index=False)
    pairs = {"E4": [("tangent", "tangent_m2"), ("joint_m0.5", "joint_m2"), ("tangent_m2", "joint_m2")]}
    default = [("tangent", "joint_base"), ("joint_base", "joint_extended"), ("tangent", "joint_extended")]
    rows = []
    for scen, g in d.groupby("scenario", sort=False):
        g = g.assign(abs_eg=g.eg_err_meV.abs(), abs_eu=g.eu_err_pct.abs())
        for col, lab in (("abs_eg", "abs Eg error (meV)"), ("abs_eu", "abs Eu error (%)")):
            wide = g.pivot_table(index="seed", columns="fit_type", values=col)
            for a, b in pairs.get(scen[:2], default):
                if a in wide and b in wide:
                    n, med, p = paired_wilcoxon(wide[a], wide[b])
                    rows.append(dict(scenario=scen, metric=lab, a=a, b=b, n=n, median_a=wide[a].median(),
                                     median_b=wide[b].median(), median_diff=med, p=p))
    w = pd.DataFrame(rows)
    w["p_holm"] = holm(w.p.values)
    e4 = d[d.scenario.str.startswith("E4") & (d.fit_type == "joint_m2")]
    bic = (f"E4: BIC picks m = 2 in {int(e4.bic_selected.astype(bool).sum())}/{len(e4)} seeds"
           if len(e4) else "")
    return d, w, bic


# ---------------------------------------------------------------- report
def fmt(df, floatfmt="{:.3g}"):
    if df is None or not len(df):
        return "(none)\n"
    d = df.copy()
    for c in d.columns:
        if d[c].dtype.kind == "f":
            d[c] = d[c].map(lambda v: "" if pd.isna(v) else ("<1e-4" if 0 < abs(v) < 1e-4 and c.startswith("p")
                                                                else floatfmt.format(v)))
    head = "| " + " | ".join(map(str, d.columns)) + " |"
    sep = "|" + "---|" * len(d.columns)
    body = ["| " + " | ".join(map(str, r)) + " |" for r in d.itertuples(index=False)]
    return "\n".join([head, sep] + body) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="src", default=os.path.join(ROOT, "results", "full"))
    ap.add_argument("--figures", default=os.path.join(ROOT, "figures", "full"))
    ap.add_argument("--readme", default=os.path.join(ROOT, "README.md"))
    ap.add_argument("--no-readme", action="store_true")
    ap.add_argument("--thresholds", default="",
                    help="thresholds.json from calibrate_threshold.py (default: <in>/thresholds.json)")
    ap.add_argument("--no-hp-best", action="store_true",
                    help="do not include <in>/hp/test.csv in the best-known minimum of studies 1 and 2")
    a = ap.parse_args()
    src = os.path.abspath(a.src)
    dst = os.path.join(src, "analysis")
    global HP_BEST
    HP_BEST = None if a.no_hp_best else hp_best_known(src)
    if HP_BEST is not None:
        print("best-known minimum of studies 1 and 2 includes the fits in hp/test.csv")
    os.makedirs(dst, exist_ok=True)
    os.makedirs(a.figures, exist_ok=True)
    thr_path = a.thresholds or os.path.join(src, "thresholds.json")
    if not os.path.exists(thr_path):
        sys.exit(f"ERROR: {thr_path} not found; run examples/calibrate_threshold.py first.")
    with open(thr_path) as fh:
        thr = json.load(fh)
    thr4, thr5 = thr["study4"]["threshold"], {k: v["threshold"] for k, v in thr["study5"].items()}
    have = {n: os.path.exists(os.path.join(src, f"{n}.csv"))
            for n in ("study1", "study3", "study4", "study5", "study2_30k", "study2_10k", "study2_60k")}
    md = ["# Full study: statistics\n\n",
          "Wilcoxon signed-rank tests are two-sided and paired by seed; Friedman tests compare all "
          "methods with seeds as blocks. p_holm: Holm-corrected within each table "
          "(per condition for pairwise method comparisons). median_diff (effect size): median of the "
          "paired differences a - b. delta_chi2: objective minus the lowest value any method reached on "
          "that dataset; reached_min: delta_chi2 <= 1. Paired differences in chi2 or delta_chi2 smaller "
          f"than {CHI2_TIE:g} (optimizer round-off between fits that reached the same minimum) count as "
          "ties: the Wilcoxon test drops them and the Friedman test ranks them as ties.\n\n",
          f"Misfit thresholds (Monte Carlo, {thr['n_patterns']} clean patterns, seeds "
          f"{thr['seeds'][0]}-{thr['seeds'][1]}, objective/dof at the TRUE parameters, 99th percentile): "
          f"study 4 ({thr['study4']['objective']}) {thr4:.4f} (mean {thr['study4']['mean']:.4f}, "
          f"sd {thr['study4']['sd']:.4f}); study 5 (Gaussian chi2) "
          + ", ".join(f"{v:.4f} for {k} parameters" for k, v in thr5.items()) + ".\n"]

    def save(df, name):
        if df is not None and len(df):
            df.to_csv(os.path.join(dst, name), index=False)

    def rates(g, col):
        return f"{int(g[col].sum())}/{len(g)}"

    if have["study4"]:
        best, fail, w, wo = analyze_study4(src, dst)
        save(fail, "stats_study4_cma_failures.csv")
        save(w, "stats_study4_naive_vs_remedy.csv")
        save(wo, "stats_study4_optimizers.csv")
        best = best.assign(flagged=best.chi2_red > thr4, at_bound=summary.at_bound(best))
        flags = (best.groupby(["scenario", "fit_type"], sort=False)
                 .apply(lambda g: pd.Series({"n": len(g), "flagged": rates(g, "flagged"),
                                             "at_bound": rates(g, "at_bound"),
                                             "median_dev_per_dof": g.chi2_red.median()}))
                 .reset_index())
        save(flags, "stats_study4_flags.csv")
        s0 = best[best.scenario.str.startswith("S0")]
        md += ["\n## Study 4: XRD misspecification (better of CMA-ES+TRF and MS-TRF per dataset)\n",
               f"False-alarm rate of the threshold {thr4:.4f} on the clean S0 fits: "
               f"{int(s0.flagged.sum())}/{len(s0)}.\n\n",
               "### CMA-ES+TRF failures (delta_chi2 > 1 against the better of the two)\n", fmt(fail),
               "\n### Misfit flags and parameters at a bound\n", fmt(flags),
               "\n### Naive vs remedied fit, absolute errors (Wilcoxon, Holm across all rows)\n", fmt(w),
               "\n### CMA-ES+TRF vs MS-TRF, objective on the same datasets\n", fmt(wo)]
    if have["study5"]:
        d5, w5, bic = analyze_study5(src, dst)
        save(w5, "stats_study5.csv")
        md += ["\n## Study 5: edge misspecification\n", bic + "\n\n",
               "### Pairwise comparisons of absolute errors (Wilcoxon, Holm across all rows)\n", fmt(w5)]
    if have["study1"]:
        d1, f1, w1 = analyze_study1(src, dst)
        save(f1, "stats_study1_friedman.csv")
        save(w1, "stats_study1_wilcoxon.csv")
        succ = (_by_method(d1, "separation_fwhm").groupby(["separation_fwhm", "method"], sort=False)
                .apply(lambda g: pd.Series({"n": len(g), "reached_min": rates(g, "reached_min"),
                                            "recovered": rates(g, "recovered"),
                                            "median_max_fwhm_err": g.max_fwhm_rel_err.median(),
                                            "median_seconds": g.seconds.median()}))
                .reset_index())
        save(succ, "study1_success.csv")
        md += ["\n## Study 1: overlapping pair\n", fmt(succ), "\n### Friedman across methods\n", fmt(f1),
               "\n### Pairwise Wilcoxon (Holm within separation and metric)\n", fmt(w1)]
    if have["study3"]:
        d3, w3 = analyze_study3(src, dst)
        save(w3, "stats_study3.csv")
        d3 = _by_method(d3, "eu_true", methods=[pilot.TANGENT] + pilot.EDGE_METHODS)
        dist3 = summary._table(d3.assign(eg_err_meV=(d3.eg_fit - d3.eg_true) * 1000,
                                         eu_err_pct=(d3.eu_fit - d3.eu_true) / d3.eu_true * 100),
                               ["eu_true", "method"],
                               {"Eg err (meV)": ("eg_err_meV", lambda v: f"{v:+.1f}"),
                                "|Eg err| (meV)": ("abs_eg_meV", lambda v: f"{v:.1f}"),
                                "Eu err (%)": ("eu_err_pct", lambda v: f"{v:+.1f}")})
        dist3["Eu defined"] = [f"{int(g.eu_fit.notna().sum())}/{len(g)}"
                               for _, g in d3.groupby(["eu_true", "method"], sort=False)]
        save(dist3, "study3_errors.csv")
        md += ["\n## Study 3: absorption edge\n", "### Error distributions, median [IQR]\n", fmt(dist3),
               "\n### Pairwise Wilcoxon on absolute errors\n", fmt(w3)]
    if any(have[k] for k in ("study2_30k", "study2_10k", "study2_60k")):
        d2, f2, w2, bt = analyze_study2(src, dst)
        save(f2, "stats_study2_friedman.csv")
        save(w2, "stats_study2_wilcoxon.csv")
        save(bt, "study2_budget_table.csv")
        succ2 = (_by_method(d2, "width_model", ["free", "shared_eta", "wh"]).groupby(["width_model", "method"], sort=False)
                 .apply(lambda g: pd.Series({"n": len(g), "reached_min": rates(g, "reached_min"),
                                             "recovered": rates(g, "recovered"),
                                             "median_max_fwhm_err": g.max_fwhm_rel_err.median(),
                                             "median_seconds": g.seconds.median()}))
                 .reset_index())
        save(succ2, "study2_success.csv")
        sweep = bt.pivot_table(index=["width_model", "method"], columns="budget",
                               values=["reached_min", "recovered"]) * 100
        sweep.columns = [f"{m} {int(b) // 1000}k (%)" for m, b in sweep.columns]
        sweep = sweep.reset_index()
        save(sweep, "study2_budget_change.csv")
        md += ["\n## Study 2: whole pattern\n", "### Success at the main budget (30k)\n", fmt(succ2),
               "\n### Budget sweep: change from 10k to 30k to 60k\n", fmt(sweep, "{:.0f}"),
               "\n### Budget sweep, full table\n", fmt(bt),
               "\n### Friedman across methods (main budget)\n", fmt(f2),
               "\n### Pairwise Wilcoxon (Holm within width model and metric)\n", fmt(w2)]

    # summary tables (median [IQR]) for studies 4 and 5, printed and kept in the report
    summary.RES = dst
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        if have["study4"]:
            summary.study4(threshold=thr4, title="better of CMA-ES+TRF and MS-TRF per dataset, 30k evals")
        if have["study5"]:
            summary.study5(thresholds=thr5)
    print(buf.getvalue())
    md += ["\n## Summary tables (median [IQR])\n", "```\n" + buf.getvalue() + "```\n"]

    # figures, all from the full-study data
    figures.RES, figures.FIG = dst, os.path.abspath(a.figures)
    figures.OBJECTIVE = thr["study4"]["objective"]
    figures.INDEPENDENT_STREAMS = bool(thr.get("independent_streams", False))  # fig1 example data
    figures.THRESHOLD4, figures.THRESHOLDS5 = thr4, thr5
    if figures.INDEPENDENT_STREAMS and os.path.exists(os.path.join(src, "study1.csv")):
        figures.fig1_median_case(os.path.join(src, "study1.csv"))  # revision: median case, not seed 0
    else:
        figures.fig_overlap_example()
    for fn in (figures.fig_study1, figures.fig_study3, figures.fig_study2, figures.fig_study4,
               figures.fig_study5, figures.fig_budget_sweep):
        try:
            fn()
        except FileNotFoundError:
            pass
    md.append(f"\nFigures: {os.path.relpath(figures.FIG, ROOT)}\n")

    report = "".join(md)
    with open(os.path.join(dst, "report.md"), "w", encoding="utf-8") as fh:
        fh.write(report)
    print("wrote", os.path.join(dst, "report.md"))

    if not a.no_readme:
        update_readme(a.readme, src, figures.FIG)


def update_readme(path, src, fig_dir):
    rel = lambda p: os.path.relpath(p, os.path.dirname(os.path.abspath(path))).replace("\\", "/")  # noqa: E731
    summary_md = os.path.join(src, "SUMMARY.md")
    block = (f"{BEGIN}\n## Full study (30 seeds)\n\n"
             + (f"Findings, key numbers and all tables: [`{rel(summary_md)}`]({rel(summary_md)}).\n"
                if os.path.exists(summary_md) else
                "Auto-generated by `examples/analyze_full.py`; interpretation still to be written.\n")
             + f"Tables only: [`{rel(os.path.join(src, 'analysis', 'report.md'))}`]"
             f"({rel(os.path.join(src, 'analysis', 'report.md'))}); "
             f"figures: `{rel(fig_dir)}/`; run environment: "
             f"`{rel(os.path.join(src, 'environment.txt'))}`.\n{END}\n")
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    if BEGIN in text and END in text:
        pre, rest = text.split(BEGIN, 1)
        post = rest.split(END, 1)[1].lstrip("\n")
        text = pre + block + "\n" + post
    elif "## Known limitations" in text:
        text = text.replace("## Known limitations", block + "\n## Known limitations", 1)
    else:
        text = text.rstrip("\n") + "\n\n" + block
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    print("updated", path)


if __name__ == "__main__":
    main()
