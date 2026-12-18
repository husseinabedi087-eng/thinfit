"""Old (results/full, shared data/optimizer stream) vs new (results/revision/streams_only,
independent streams, original methods) for study 1 and study 2 at 30k. Writes
results/revision/streams_only/streams_check_tables.md and streams_check_*.csv. Read-only for
results/full.

Reached minimum: delta <= 1 against the best objective any method reached on the same dataset.
  * "30k-only" reference: best over the six methods at 30k (the only definition the new run
    supports; applied to old and new alike).
  * "paper" reference (old only): best over all methods AND budgets 10k/30k/60k, as used in
    results/full/analysis (and hence in the paper).
Old and new use different datasets (the data seed changed), so old-vs-new rate differences are
tested with Fisher's exact test (unpaired), Holm-corrected within each table.
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import details_io  # noqa: E402
from analyze_full import add_best_known, method_tests, holm, fmt, METHODS, CHI2_TIE  # noqa: E402

FULL, REV = os.path.join(ROOT, "results", "full"), os.path.join(ROOT, "results", "revision", "streams_only")
OUT = os.path.join(REV, "streams_check_tables.md")


def load(which):
    if which == "old":
        s1 = pd.read_csv(os.path.join(FULL, "study1.csv"))
        s2 = pd.read_csv(os.path.join(FULL, "study2_30k.csv"))
    else:
        s1 = pd.read_csv(os.path.join(REV, "study1.csv"))
        s2 = pd.read_csv(os.path.join(REV, "study2_30k.csv"))
    s1 = add_best_known(s1, ["separation_fwhm", "seed"])
    s2 = add_best_known(s2, ["width_model", "seed"])
    return s1, s2


def rates(d, cond):
    g = d.groupby([cond, "method"])
    t = pd.DataFrame({"reached_min": g.reached_min.sum(), "recovered": g.recovered.sum(), "n": g.size(),
                      "median_worst_fwhm_err_pct": g.max_fwhm_rel_err.median() * 100}).reset_index()
    t["method"] = pd.Categorical(t.method, METHODS, ordered=True)
    return t.sort_values([cond, "method"]).reset_index(drop=True)


def compare(old, new, cond):
    m = old.merge(new, on=[cond, "method"], suffixes=("_old", "_new"))
    for k in ("reached_min", "recovered"):
        p = [fisher_exact([[a, n - a], [b, n2 - b]])[1]
             for a, n, b, n2 in zip(m[f"{k}_old"], m.n_old, m[f"{k}_new"], m.n_new)]
        m[f"{k}_p"] = p
        m[f"{k}_p_holm"] = holm(np.array(p))
    m["d_worst_fwhm_err_pct"] = m.median_worst_fwhm_err_pct_new - m.median_worst_fwhm_err_pct_old
    return m


def wh_errors(d):
    w = d[d.width_model == "wh"].copy()
    rows = []
    for meth in METHODS + ["MS-TRF + CMA-ES+TRF"]:
        g = w[w.method.isin(["MS-TRF", "CMA-ES+TRF"])] if "+" in meth and meth.startswith("MS") else w[w.method == meth]
        r = {"method": meth, "n": len(g)}
        for c in ("ZnO_D", "PbS_D", "ZnO_eps", "PbS_eps"):
            e = (g[c + "_fit"] - g[c + "_true"]) / g[c + "_true"] * 100
            r[f"{c} median abs err %"] = e.abs().median()
            r[f"{c} median signed %"] = e.median()
        rows.append(r)
    return pd.DataFrame(rows)


def significant_pairs(pw, cond, metric):
    """Set of (condition, a, b, direction) with Holm p < 0.05, direction from the median paired difference."""
    s = set()
    for r in pw[pw.metric == metric].itertuples(index=False):
        if r.p_holm < 0.05:
            s.add((getattr(r, cond), r.a, r.b, "a<b" if r.median_diff < 0 else ("a>b" if r.median_diff > 0 else "a~b")))
    return s


def side_file_stats():
    rows = []
    for part, cond in (("study1", "separation_fwhm"), ("study2_30k", "width_model")):
        recs, _ = details_io.load_details(os.path.join(REV, f"{part}_details.jsonl.gz"))
        d = pd.DataFrame(recs)
        for c, g in d.groupby(cond):
            ms = g[g.method == "MS-TRF"]
            hy = g[g.method == "CMA-ES+TRF"]
            cm = g[g.method == "CMA-ES"]
            rows.append({"study": part, "condition": c,
                         "MS-TRF restarts median [min, max]":
                             f"{ms.ms_trf_restarts.median():.0f} [{ms.ms_trf_restarts.min()}, {ms.ms_trf_restarts.max()}]",
                         "MS-TRF evals per restart (median)": f"{(ms.evals_used / ms.ms_trf_restarts).median():.0f}",
                         "CMA-ES+TRF evals_used median [min, max]":
                             f"{hy.evals_used.median():.0f} [{hy.evals_used.min()}, {hy.evals_used.max()}]",
                         "CMA-ES+TRF budget used (median %)": f"{100 * (hy.evals_used / hy.budget).median():.1f}",
                         "CMA-ES+TRF IPOP restarts (median)": f"{hy.cma_restarts.median():.0f}",
                         "CMA-ES IPOP restarts median [max]; largest pop.":
                             f"{cm.cma_restarts.median():.0f} [{cm.cma_restarts.max()}]; {max(max(p) for p in cm.cma_popsizes)}"})
    return pd.DataFrame(rows)


def main():
    o1, o2 = load("old")
    n1, n2 = load("new")
    paper2 = pd.read_csv(os.path.join(FULL, "analysis", "study2.csv"))  # reached_min vs all budgets
    md = ["# Streams check: tables\n\n",
          f"Old = results/full (shared stream), new = results/revision (independent streams). Different "
          f"datasets, same generator settings, 30 seeds each. Ties in delta below {CHI2_TIE:g} count as "
          f"ties (as in analyze_full.py).\n"]
    t1 = compare(rates(o1, "separation_fwhm"), rates(n1, "separation_fwhm"), "separation_fwhm")
    t2 = compare(rates(o2, "width_model"), rates(n2, "width_model"), "width_model")
    p2 = rates(paper2, "width_model")[["width_model", "method", "reached_min"]].rename(
        columns={"reached_min": "reached_min_paper_def"})
    t2 = t2.merge(p2, on=["width_model", "method"])
    t1.to_csv(os.path.join(REV, "streams_check_study1.csv"), index=False)
    t2.to_csv(os.path.join(REV, "streams_check_study2.csv"), index=False)
    md += ["\n## Study 1: per separation and method\n", fmt(t1),
           "\n## Study 2 at 30k: per width model and method (reached_min_* use the 30k-only reference; "
           "reached_min_paper_def = old run, reference over all budgets)\n", fmt(t2)]
    whe = wh_errors(o2).merge(wh_errors(n2), on="method", suffixes=(" old", " new"))
    whe.to_csv(os.path.join(REV, "streams_check_wh_errors.csv"), index=False)
    md += ["\n## Study 2 WH: size and strain errors (%)\n", fmt(whe)]
    # statistics
    concl = []
    for name, (o, n, cond) in {"study1": (o1, n1, "separation_fwhm"), "study2_30k": (o2, n2, "width_model")}.items():
        res = {}
        for tag, d in (("old", o), ("new", n)):
            f1, w1 = method_tests(d, cond, "delta_chi2", "delta_chi2")
            f2, w2 = method_tests(d, cond, "max_fwhm_rel_err", "max_fwhm_rel_err")
            res[tag] = (pd.concat([f1, f2]), pd.concat([w1, w2]))
            pd.concat([f1, f2]).to_csv(os.path.join(REV, f"streams_check_{name}_friedman_{tag}.csv"), index=False)
            pd.concat([w1, w2]).to_csv(os.path.join(REV, f"streams_check_{name}_wilcoxon_{tag}.csv"), index=False)
        fo, fn = res["old"][0], res["new"][0]
        fr = fo.merge(fn, on=[cond, "metric"], suffixes=("_old", "_new"))[
            [cond, "metric", "chi2_F_old", "p_holm_old", "chi2_F_new", "p_holm_new"]]
        md += [f"\n## {name}: Friedman across methods\n", fmt(fr)]
        for metric in ("delta_chi2", "max_fwhm_rel_err"):
            so = significant_pairs(res["old"][1], cond, metric)
            sn = significant_pairs(res["new"][1], cond, metric)
            concl.append(dict(study=name, metric=metric, significant_old=len(so), significant_new=len(sn),
                              same=len(so & sn), only_old="; ".join(f"{c} {a} vs {b} ({d})" for c, a, b, d in sorted(so - sn)),
                              only_new="; ".join(f"{c} {a} vs {b} ({d})" for c, a, b, d in sorted(sn - so))))
        # MS-TRF vs every other method on delta: is MS-TRF ever significantly worse?
        for tag in ("old", "new"):
            w = res[tag][1]
            w = w[(w.metric == "delta_chi2") & (w.a == "MS-TRF")]
            worse = w[(w.p_holm < 0.05) & (w.median_diff > 0)]
            concl.append(dict(study=name, metric=f"MS-TRF significantly worse than another method ({tag})",
                              significant_old=len(worse) if tag == "old" else "", significant_new=len(worse) if tag == "new" else "",
                              same="", only_old="", only_new=""))
            if name == "study2_30k":
                h = w[w.b == "CMA-ES+TRF"][[cond, "median_a", "median_b", "median_diff", "p", "p_holm"]]
                h.to_csv(os.path.join(REV, f"streams_check_mstrf_vs_hybrid_{tag}.csv"), index=False)
                md += [f"\n## Study 2: MS-TRF vs CMA-ES+TRF on delta ({tag})\n", fmt(h)]
    cdf = pd.DataFrame(concl)
    cdf.to_csv(os.path.join(REV, "streams_check_pairwise_changes.csv"), index=False)
    md += ["\n## Pairwise Wilcoxon (Holm p < 0.05): old vs new sets of significant pairs\n", fmt(cdf)]
    # wall time (new run: resumed part only for study 2, the first part ran on battery power)
    wt = []
    for part, o, n, cond in (("study1", o1, n1, "separation_fwhm"), ("study2_30k", o2, n2, "width_model")):
        if part == "study2_30k":
            n = n[n.run_id == sorted(n.run_id.unique())[-1]]
        for meth in METHODS:
            wt.append(dict(study=part, method=meth, old_median_s=o[o.method == meth].seconds.median(),
                           new_median_s=n[n.method == meth].seconds.median()))
    wt = pd.DataFrame(wt)
    md += ["\n## Wall time per fit (median s; new study 2 = resumed run only, mains power)\n", fmt(wt)]
    sf = side_file_stats()
    sf.to_csv(os.path.join(REV, "streams_check_side_files.csv"), index=False)
    md += ["\n## New information from the side files\n", fmt(sf)]
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("".join(md))
    print("".join(md))


if __name__ == "__main__":
    main()
