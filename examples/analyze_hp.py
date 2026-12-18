"""Analysis of the hyperparameter-sensitivity study (examples/hp_runs.py), JAP revision step 5.

Reads results/revision/hp/{tune,test}.csv and the default-setting results of the full re-run
(results/revision/study1.csv, study2_10k/30k/60k.csv; same datasets, same optimizer streams).
Writes into results/revision/hp/analysis/:
  tuning_grid.csv        reached minimum and median delta per configuration and tuning dataset
  test_table.csv         per test dataset and arm: reached minimum, recovered, median delta
  test_friedman.csv      Friedman test across the arms per test dataset (delta, tie tolerance 1e-3)
  test_wilcoxon.csv      paired Wilcoxon (tuned vs default, tuned vs MS-TRF / CMA-ES+TRF), Holm per dataset
  improvement.csv        default -> tuned per family and dataset
  checks.json            consistency checks (row counts, budgets, PSO tuned == default, best-known changes)
and figures/revision/fig_hp_sensitivity.png. The tables of results/revision/hp/HP_SENSITIVITY.md are
filled from these CSVs between its <!-- BEGIN name --> / <!-- END name --> markers (prose untouched).

best-known minimum (delta = deviance - best-known; reached = delta <= 1), as in the paper:
  Study 2: per (width model, seed) over every method and budget of results/revision (10k, 30k, 60k)
           and every tuned run (30k, 60k);
  Study 1: per (separation, seed) over every method of results/revision and every tuned run.
Usage: python examples/analyze_hp.py [--rev results/revision] [--figures figures/revision]
"""
import argparse
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import analyze_full as af  # noqa: E402  (holm, paired_wilcoxon, friedman, CHI2_TIE)
import hp_runs  # noqa: E402

FAMILIES = hp_runs.FAMILIES
TEST_ORDER = hp_runs.TEST_DATASETS
DS_LABEL = {"s2_free_30k": "S2 free 30k", "s2_shared_eta_30k": "S2 shared-η 30k", "s2_wh_30k": "S2 WH 30k",
            "s2_wh_60k": "S2 WH 60k", "s1_0.5_15k": "S1 0.5 FWHM", "s1_1.0_15k": "S1 1 FWHM",
            "s1_2.0_15k": "S1 2 FWHM"}


def load(rev):
    hp = os.path.join(rev, "hp")
    tune = pd.read_csv(os.path.join(hp, "tune.csv"))
    test = pd.read_csv(os.path.join(hp, "test.csv"))
    with open(os.path.join(hp, "best_configs.json"), encoding="utf-8") as fh:
        best = json.load(fh)["best"]
    s1 = pd.read_csv(os.path.join(rev, "study1.csv"))
    s1["dataset"] = "s1_" + s1.separation_fwhm.map("{:.1f}".format) + "_15k"
    s2 = pd.concat([pd.read_csv(os.path.join(rev, f"study2_{b}.csv")) for b in ("10k", "30k", "60k")],
                   ignore_index=True)
    s2["dataset"] = "s2_" + s2.width_model + "_" + (s2.budget // 1000).astype(str) + "k"
    return tune, test, best, s1, s2


def arms_frame(test, best, s1, s2):
    """One row per (dataset, arm, seed) on the test datasets, with the deviance and recovery."""
    keep = ["dataset", "seed", "chi2", "recovered", "max_fwhm_rel_err", "evals_used", "budget"]
    rev = pd.concat([s1, s2], ignore_index=True)
    rev = rev[rev.dataset.isin(TEST_ORDER)]
    out = []
    for m in ("MS-TRF", "CMA-ES+TRF"):
        out.append(rev[rev.method == m][keep].assign(arm=m, family="reference"))
    for fam in FAMILIES:
        out.append(rev[rev.method == fam][keep].assign(arm=f"{fam} default", family=fam))
        t = test[test.config == best[fam]][keep]
        out.append(t.assign(arm=f"{fam} tuned", family=fam))
    return pd.concat(out, ignore_index=True)


def best_known(arms, s1, s2, test):
    """Best-known deviance per dataset key (Study 2: width model; Study 1: separation) and seed."""
    t = test.copy()
    t["key"] = np.where(t.dataset.str.startswith("s2"), "s2_" + t.width_model.astype(str),
                        "s1_" + t.separation_fwhm.astype(str))
    a = s2.assign(key="s2_" + s2.width_model)[["key", "seed", "chi2"]]
    b = s1.assign(key="s1_" + s1.separation_fwhm.astype(str))[["key", "seed", "chi2"]]
    old = pd.concat([a, b]).groupby(["key", "seed"]).chi2.min().rename("best_rev")
    new = pd.concat([old.reset_index().rename(columns={"best_rev": "chi2"}), t[["key", "seed", "chi2"]]]) \
        .groupby(["key", "seed"]).chi2.min().rename("best_known")
    return pd.concat([old, new], axis=1).reset_index()


def key_of(ds):
    study, arg, _ = hp_runs.DATASETS[ds]
    return f"s2_{arg}" if study == "study2" else f"s1_{arg}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rev", default=os.path.join(ROOT, "results", "revision"))
    ap.add_argument("--figures", default=os.path.join(ROOT, "figures", "revision"))
    a = ap.parse_args()
    dst = os.path.join(a.rev, "hp", "analysis")
    os.makedirs(dst, exist_ok=True)
    tune, test, best, s1, s2 = load(a.rev)
    checks = {}

    # ---------------- tuning grid
    s, best_re = hp_runs.tuning_summary(tune)
    checks["selection_reproduced"] = best_re == best
    s.to_csv(os.path.join(dst, "tuning_grid.csv"), index=False, lineterminator="\n")

    # ---------------- test phase
    arms = arms_frame(test, best, s1, s2)
    bk = best_known(arms, s1, s2, test)
    arms["key"] = arms.dataset.map(key_of)
    arms = arms.merge(bk, on=["key", "seed"], how="left")
    arms["delta"] = arms.chi2 - arms.best_known
    arms["reached"] = arms.delta <= 1.0
    lowered = bk[bk.best_known < bk.best_rev - 1.0]
    checks["best_known_lowered_by_more_than_1"] = lowered.assign(
        by=lowered.best_rev - lowered.best_known).to_dict("records")
    checks["rows"] = {arm: int(n) for arm, n in arms.groupby("arm").size().items()}
    checks["budget_exact"] = bool((arms.evals_used == arms.budget).all())
    p_t = arms[arms.arm == "PSO tuned"].set_index(["dataset", "seed"]).chi2
    p_d = arms[arms.arm == "PSO default"].set_index(["dataset", "seed"]).chi2
    checks["pso_tuned_identical_to_default"] = bool((p_t.sort_index() == p_d.sort_index()).all())
    for fam in FAMILIES:  # tuned config equal to the default: rows must be identical
        if hp_runs.CONFIGS[best[fam]]["default"]:
            checks[f"{fam}_tuned_is_default"] = True

    arm_order = ["MS-TRF", "CMA-ES+TRF"] + [f"{f} {k}" for f in FAMILIES for k in ("default", "tuned")]
    tab = (arms.groupby(["dataset", "arm"])
           .agg(n=("seed", "size"), reached=("reached", "sum"), recovered=("recovered", "sum"),
                median_delta=("delta", "median"), median_max_fwhm_err=("max_fwhm_rel_err", "median"))
           .reset_index())
    tab["_d"] = tab.dataset.map(TEST_ORDER.index)
    tab["_a"] = tab.arm.map(arm_order.index)
    tab = tab.sort_values(["_d", "_a"]).drop(columns=["_d", "_a"])
    tab.to_csv(os.path.join(dst, "test_table.csv"), index=False, lineterminator="\n")

    # Friedman (distinct arms only: PSO tuned == PSO default is dropped) and Wilcoxon
    fr, pw = [], []
    for ds in TEST_ORDER:
        g = arms[arms.dataset == ds]
        wide = g.pivot_table(index="seed", columns="arm", values="delta")
        cols = [c for c in arm_order if c in wide and not (c.endswith("tuned") and
                                                           hp_runs.CONFIGS[best[c.split()[0]]]["default"])]
        w = wide[cols].where(wide[cols].abs() >= af.CHI2_TIE, 0.0)
        n, stat, p = af.friedman(w)
        fr.append(dict(dataset=ds, arms=len(cols), n_seeds=n, chi2_F=stat, p=p))
        rows = []
        for fam in FAMILIES:
            tuned = f"{fam} tuned"
            pairs = [(tuned, "MS-TRF"), (tuned, "CMA-ES+TRF")]
            if not hp_runs.CONFIGS[best[fam]]["default"]:
                pairs.insert(0, (tuned, f"{fam} default"))
            for x, y in pairs:
                n, med, p = af.paired_wilcoxon(wide[x], wide[y], tie_tol=af.CHI2_TIE)
                rows.append(dict(dataset=ds, a=x, b=y, n=n, median_delta_a=wide[x].median(),
                                 median_delta_b=wide[y].median(), median_diff=med, p=p))
        for r, ph in zip(rows, af.holm([r["p"] for r in rows])):
            r["p_holm"] = ph
        pw += rows
    fr = pd.DataFrame(fr)
    fr["p_holm"] = af.holm(fr.p.values)
    fr.to_csv(os.path.join(dst, "test_friedman.csv"), index=False, lineterminator="\n")
    pw = pd.DataFrame(pw)
    pw.to_csv(os.path.join(dst, "test_wilcoxon.csv"), index=False, lineterminator="\n")

    # default -> tuned
    imp = []
    for ds in TEST_ORDER:
        for fam in FAMILIES:
            d0 = tab[(tab.dataset == ds) & (tab.arm == f"{fam} default")].iloc[0]
            d1 = tab[(tab.dataset == ds) & (tab.arm == f"{fam} tuned")].iloc[0]
            imp.append(dict(dataset=ds, family=fam, config=best[fam], reached_default=int(d0.reached),
                            reached_tuned=int(d1.reached), recovered_default=int(d0.recovered),
                            recovered_tuned=int(d1.recovered), median_delta_default=d0.median_delta,
                            median_delta_tuned=d1.median_delta,
                            delta_ratio=d1.median_delta / d0.median_delta if d0.median_delta > 0 else np.nan))
    pd.DataFrame(imp).to_csv(os.path.join(dst, "improvement.csv"), index=False, lineterminator="\n")
    with open(os.path.join(dst, "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(checks, fh, indent=2, default=str)
    print(json.dumps(checks, indent=1, default=str))
    figure(s, tab, best, a.figures)
    fill_report(os.path.join(a.rev, "hp", "HP_SENSITIVITY.md"),
                md_tables(s, tab, fr, pw, best))


# ------------------------------------------------------------------ report tables
def _d(v):
    """Median delta for the report: < 0.001 is optimizer round-off at the minimum."""
    if pd.isna(v):
        return ""
    if v < 1e-3:
        return "<0.001"
    if v < 1e4:
        return f"{v:.3g}"
    m, e = f"{v:.2e}".split("e")
    return f"{m}e{int(e)}"


def _p(v):
    return "" if pd.isna(v) else (f"{v:.2g}" if v >= 1e-3 else f"{v:.1e}")


def md_tables(s, tab, fr, pw, best):
    t = {}
    ds1, ds2 = hp_runs.TUNE_DATASETS
    lines = ["| family | configuration | S2 WH 30k reached /10 | S2 WH median Δ | S1 1 FWHM reached /10 | "
             "S1 median Δ | reached /20 | median Δ (20 runs) | rank |", "|---|---|---|---|---|---|---|---|---|"]
    for fam in ["CMA-ES", "DE", "PSO", "GWO", "reference"]:
        for _, r in s[s.family == fam].iterrows():
            name = r.config + (" **(default)**" if r.default and fam != "reference" else "") + \
                (" **← selected**" if best.get(fam) == r.config else "")
            lines.append(f"| {fam} | {name} | {r[f'reached_{ds1}']} | {_d(r[f'median_delta_{ds1}'])} | "
                         f"{r[f'reached_{ds2}']} | {_d(r[f'median_delta_{ds2}'])} | {r.reached_total} | "
                         f"{_d(r.median_delta)} | {r.rank_in_family if fam != 'reference' else ''} |")
    t["tuning"] = "\n".join(lines)
    arms = ["MS-TRF", "CMA-ES+TRF"] + [f"{f} {k}" for f in FAMILIES for k in ("default", "tuned")]
    head = "| arm | " + " | ".join(DS_LABEL[d] for d in TEST_ORDER) + " |"
    sep = "|---|" + "---|" * len(TEST_ORDER)
    for key, col, fmt in (("test_reached", "reached", str), ("test_recovered", "recovered", str),
                          ("test_delta", "median_delta", _d)):
        lines = [head, sep]
        for arm in arms:
            vals = [fmt(tab[(tab.dataset == d) & (tab.arm == arm)][col].iloc[0]) for d in TEST_ORDER]
            label = arm + (" (= default)" if arm.endswith("tuned") and
                           hp_runs.CONFIGS[best[arm.split()[0]]]["default"] else "")
            lines.append(f"| {label} | " + " | ".join(vals) + " |")
        t[key] = "\n".join(lines)
    lines = ["| dataset | arms | seeds | Friedman χ² | p | p (Holm, 7 datasets) |", "|---|---|---|---|---|---|"]
    for _, r in fr.iterrows():
        lines.append(f"| {DS_LABEL[r.dataset]} | {r.arms} | {r.n_seeds} | {r.chi2_F:.1f} | {r.p:.1e} | {r.p_holm:.1e} |")
    t["friedman"] = "\n".join(lines)
    lines = [head.replace("| arm |", "| comparison (a vs b) |"), sep]
    comps = list(dict.fromkeys(zip(pw.a, pw.b)))
    for a_, b_ in comps:
        cells = []
        for d in TEST_ORDER:
            r = pw[(pw.dataset == d) & (pw.a == a_) & (pw.b == b_)].iloc[0]
            sign = "=" if r.median_diff == 0 else ("a better" if r.median_diff < 0 else "a worse")
            cells.append(f"{_p(r.p_holm)} ({sign})")
        lines.append(f"| {a_} vs {b_} | " + " | ".join(cells) + " |")
    t["wilcoxon"] = "\n".join(lines)
    return t


def fill_report(path, tables):
    """Write every table to <dir of path>/analysis/report_tables.md (always), then replace the text
    between <!-- BEGIN name --> and <!-- END name --> in `path` (if that report exists)."""
    side = os.path.join(os.path.dirname(path), "analysis", "report_tables.md")
    os.makedirs(os.path.dirname(side), exist_ok=True)
    with open(side, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"# Generated tables ({os.path.basename(path)} blocks)\n\nWritten by the analysis "
                 "script; do not edit.\n")
        for name, body in tables.items():
            fh.write(f"\n## {name}\n\n{body}\n")
    if not os.path.exists(path):
        return
    with open(path, encoding="utf-8") as fh:
        txt = fh.read()
    for name, body in tables.items():
        b, e = f"<!-- BEGIN {name} -->", f"<!-- END {name} -->"
        if b in txt and e in txt:
            i, j = txt.index(b) + len(b), txt.index(e)
            txt = txt[:i] + "\n" + body + "\n" + txt[j:]
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(txt)


def figure(s, tab, best, fig_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    import figures as F  # house style (rcParams, inks)

    fig = plt.figure(figsize=(3.4, 4.9))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.55], hspace=0.42)
    # (a) tuning: reached-minimum runs (of 20) per configuration
    ax = fig.add_subplot(gs[0])
    fams = ["CMA-ES", "DE", "PSO", "GWO"]
    rng = np.random.default_rng(0)
    for i, fam in enumerate(fams):
        g = s[s.family == fam]
        rest = g[~g.default & (g.config != best[fam]) & ~g.config.isin(["L-SHADE", "BIPOP-CMA-ES"])]
        x = i + rng.uniform(-0.2, 0.2, len(rest))
        ax.scatter(x, rest.reached_total, s=16, color=F.INK2, alpha=0.55, lw=0, zorder=2)
        dflt = g[g.default]
        if len(dflt):
            ax.scatter(i, dflt.reached_total.iloc[0], s=60, facecolor="none", edgecolor=F.S2, lw=1.6,
                       zorder=3, label="default" if i == 0 else None)
        b = g[g.config == best[fam]]
        ax.scatter(i, b.reached_total.iloc[0], s=55, marker="*", color=F.S1, zorder=4,
                   label="selected" if i == 0 else None)
        for name, mk in (("L-SHADE", "s"), ("BIPOP-CMA-ES", "D")):
            h = g[g.config == name]
            if len(h):
                ax.scatter(i + 0.32, h.reached_total.iloc[0], s=22, marker=mk, facecolor="white",
                           edgecolor=F.INK, lw=1.0, zorder=4, label=name)
    ax.axhline(20, color=F.INK2, lw=0.8, ls="--")
    ax.text(3.45, 20.6, "MS-TRF, CMA-ES+TRF", fontsize=6.5, color=F.INK2, ha="right", va="bottom")
    ax.set_xticks(range(len(fams)), fams)
    ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(-1, 24)
    ax.set_ylabel("Reached min. (of 20)", fontsize=8)
    ax.set_title("(a) Tuning grid, seeds 1000–1009", fontsize=8, loc="left", color=F.INK)
    ax.legend(fontsize=6.3, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.17), handletextpad=0.2,
              columnspacing=0.8)
    ax.tick_params(labelsize=7.5)
    # (b) test: reached minimum (of 30) per arm and dataset
    ax = fig.add_subplot(gs[1])
    arms = ["MS-TRF", "CMA-ES+TRF", "CMA-ES tuned", "CMA-ES default", "DE tuned", "DE default",
            "PSO default", "GWO tuned", "GWO default"]
    labels = [a.replace(" default", " (default)").replace(" tuned", " (tuned)") for a in arms]
    labels[arms.index("PSO default")] = "PSO (default = tuned)"
    M = np.array([[int(tab[(tab.dataset == ds) & (tab.arm == a)].reached.iloc[0]) for ds in TEST_ORDER]
                  for a in arms])
    cmap = LinearSegmentedColormap.from_list("b", ["#f4f3ef", "#9cc1ec", F.S1, "#123f75"])
    ax.imshow(M, cmap=cmap, vmin=0, vmax=30, aspect="auto")
    for (r, c), v in np.ndenumerate(M):
        ax.text(c, r, str(v), ha="center", va="center", fontsize=6.8, color="white" if v >= 18 else F.INK)
    ax.set_xticks(range(len(TEST_ORDER)), [DS_LABEL[d] for d in TEST_ORDER], rotation=45, ha="right", fontsize=6.8)
    ax.set_yticks(range(len(arms)), labels, fontsize=7)
    ax.grid(False)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("(b) Test, seeds 0–29: reached min. (of 30)", fontsize=8, loc="left", color=F.INK)
    os.makedirs(fig_dir, exist_ok=True)
    fig.savefig(os.path.join(fig_dir, "fig_hp_sensitivity.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
