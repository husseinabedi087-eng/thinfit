"""Success-threshold sensitivity for "reached the minimum" (Reviewer 3, minor 1).

Delta = objective - lowest objective any method reached on that dataset (study 2: over all
methods AND budgets, as in analyze_full.py). Criteria: Delta <= 1, 2, 5, 10 (absolute, deviance
units) and Delta <= 1e-4 x best objective (relative). For each criterion: counts per condition
and method, the method ranking (total count over conditions, ties share a rank), and whether
DE, PSO and GWO stay at 0/30.

The best-known minimum also includes the hyperparameter-study test fits (<in>/hp/test.csv) when
present, as in analyze_full.py; --no-hp-best leaves them out.
Usage: python examples/threshold_sensitivity.py [--in results/revision] [--out <in>/analysis] [--no-hp-best]
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
METHODS = ["MS-TRF", "CMA-ES+TRF", "CMA-ES", "DE", "PSO", "GWO"]
CRITERIA = [("abs 1", 1.0, None), ("abs 2", 2.0, None), ("abs 5", 5.0, None), ("abs 10", 10.0, None),
            ("rel 1e-4", None, 1e-4)]


def _with_extra(d, keys, best, extra):
    if extra is None:
        return best
    return np.fmin(best.values, d[keys].merge(extra, on=keys, how="left").chi2_extra.values)


def load(src, hp_best=True):
    from analyze_full import hp_best_known
    extra = hp_best_known(src) if hp_best else None
    s1 = pd.read_csv(os.path.join(src, "study1.csv"))
    s1["best"] = s1.groupby(["separation_fwhm", "seed"]).chi2.transform("min")
    s1["best"] = _with_extra(s1, ["separation_fwhm", "seed"], s1["best"], extra and extra["study1"])
    s1["study"], s1["condition"] = "study1", "sep " + s1.separation_fwhm.astype(str)
    parts = [pd.read_csv(os.path.join(src, f"study2_{b}.csv")) for b in ("10k", "30k", "60k")]
    s2 = pd.concat(parts, ignore_index=True)
    s2["best"] = s2.groupby(["width_model", "seed"]).chi2.transform("min")
    s2["best"] = _with_extra(s2, ["width_model", "seed"], s2["best"], extra and extra["study2"])
    s2["study"] = "study2_" + (s2.budget // 1000).astype(str) + "k"
    s2["condition"] = s2.width_model
    d = pd.concat([s1, s2], ignore_index=True)[["study", "condition", "method", "seed", "chi2", "best"]]
    d["delta"] = d.chi2 - d.best
    return d


def counts(d):
    rows = []
    for name, a, r in CRITERIA:
        tol = a if a is not None else r * d.best
        ok = d.delta <= tol
        g = d.assign(ok=ok).groupby(["study", "condition", "method"]).ok.sum().astype(int)
        for (st, cond, m), v in g.items():
            rows.append(dict(criterion=name, study=st, condition=cond, method=m, reached=v))
    return pd.DataFrame(rows)


def ranking(c):
    rows = []
    for (crit, st), g in c.groupby(["criterion", "study"], sort=False):
        tot = g.groupby("method").reached.sum().reindex(METHODS)
        rank = tot.rank(ascending=False, method="min").astype(int)
        order = " > ".join(f"{m} ({tot[m]})" for m in tot.sort_values(ascending=False, kind="stable").index)
        rows.append(dict(criterion=crit, study=st, ranking=order,
                         **{f"rank {m}": rank[m] for m in METHODS},
                         dpg_all_zero=bool(g[g.method.isin(["DE", "PSO", "GWO"])].reached.eq(0).all()),
                         dpg_max=int(g[g.method.isin(["DE", "PSO", "GWO"])].reached.max())))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="src", default=os.path.join(ROOT, "results", "revision"))
    ap.add_argument("--out", default="")
    ap.add_argument("--no-hp-best", action="store_true")
    a = ap.parse_args()
    out = a.out or os.path.join(a.src, "analysis")
    os.makedirs(out, exist_ok=True)
    d = load(a.src, not a.no_hp_best)
    c = counts(d)
    wide = c.pivot_table(index=["study", "condition", "method"], columns="criterion", values="reached",
                         sort=False)[[n for n, _, _ in CRITERIA]].reset_index()
    wide["method"] = pd.Categorical(wide.method, METHODS)
    wide = wide.sort_values(["study", "condition", "method"])
    r = ranking(c)
    wide.to_csv(os.path.join(out, "sensitivity_reached_min.csv"), index=False)
    r.to_csv(os.path.join(out, "sensitivity_ranking.csv"), index=False)
    # spread of the best objective, to read the relative criterion in absolute units
    b = d.drop_duplicates(["study", "condition", "seed"]).groupby(["study", "condition"]).best.agg(["min", "median", "max"])
    b["1e-4 x median"] = b["median"] * 1e-4
    b.to_csv(os.path.join(out, "sensitivity_best_objective.csv"))
    pd.set_option("display.width", 250)
    print(wide.to_string(index=False))
    print(r[["criterion", "study", "ranking", "dpg_all_zero", "dpg_max"]].to_string(index=False))
    print(b.to_string())


if __name__ == "__main__":
    main()
