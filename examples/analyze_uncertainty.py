"""Analysis of the step 6 identifiability and uncertainty runs (examples/uncertainty_runs.py).

Reads <src>/<part>.jsonl.gz, writes <src>/analysis/*.csv, fills the tables of
<src>/UNCERTAINTY_REPORT.md between <!-- BEGIN name --> / <!-- END name --> markers (prose is
left alone) and draws figures/revision/fig_uncertainty.png.
Usage: python examples/analyze_uncertainty.py [--src results/revision/uncertainty] [--figures figures/revision]
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)
import details_io  # noqa: E402
import uncertainty_tools as U  # noqa: E402
from analyze_hp import fill_report  # noqa: E402

SEPS = (0.5, 1.0, 2.0)
PEAKS = ("PbS(400)", "ZnO(103)")
PK = ("x0", "height", "fwhm", "eta")
S1_NAMES = [f"{p}:{k}" for p in PEAKS for k in PK] + ["bg0", "bg1", "bg2"]
W_TRUE = 0.20


def load(src, part):
    recs, _ = details_io.load_details(os.path.join(src, f"{part}.jsonl.gz"))
    return recs


def frac(k, n):
    lo, hi = U.wilson(k, n)
    return f"{k}/{n} [{max(0.0, 100 * lo):.0f}–{min(100.0, 100 * hi):.0f} %]" if n else "–"


def _sorted_cov(rec):
    """Fisher covariance of [PbS x0, h, w, eta, ZnO x0, h, w, eta, bg0..2] in 2-theta order."""
    cov = np.asarray(rec["fisher_cov"], float)
    idx = ([4, 5, 6, 7, 0, 1, 2, 3] if rec["swapped"] else list(range(8))) + [8, 9, 10]
    return cov[np.ix_(idx, idx)]


def _sorted_vec(rec):
    pk = np.asarray(rec["peaks"], float)
    return np.concatenate([pk.ravel(), rec["bg"]])


def _truth_vec(rec):
    return np.concatenate([np.asarray(rec["peaks_true"], float).ravel(), rec["bg_true"]])


# ------------------------------------------------------------------ study 1
def s1_tables(src):
    base = {(r["sep"], r["seed"]): r for r in load(src, "s1_base")}
    prof = load(src, "s1_profile")
    boot = load(src, "s1_boot")
    rows = []
    # bootstrap samples per dataset
    bs = {}
    for r in boot:
        bs.setdefault((r["sep"], r["seed"]), []).append(np.concatenate([np.ravel(r["peaks"]), r["bg"], [r["f"], r["swapped"]]]))
    bs = {k: np.array(v) for k, v in bs.items()}
    pr = {(r["sep"], r["seed"], r["peak"]): r for r in prof}
    for (sep, seed), b in sorted(base.items()):
        x, tr = _sorted_vec(b), _truth_vec(b)
        cov = _sorted_cov(b)
        fixed = np.asarray(b["at_bound"], bool)
        fixed_sorted = fixed[([4, 5, 6, 7, 0, 1, 2, 3] if b["swapped"] else list(range(8))) + [8, 9, 10]]
        row = dict(sep=sep, seed=seed, best_f=b["best_f"], f_true=b["f_true"], fisher_ok=b["fisher_ok"],
                   fisher_cond=b["fisher_cond"], n_at_bound=int(fixed.sum()))
        samp = bs.get((sep, seed))
        row["B"] = 0 if samp is None else len(samp)
        if samp is not None:
            row["boot_swapped"] = float(np.mean(samp[:, -1]))
        for j, name in enumerate(S1_NAMES):
            row[f"{name}:fit"], row[f"{name}:true"] = x[j], tr[j]
            row[f"{name}:at_bound"] = bool(fixed_sorted[j])
            for lev, z in ((95, 1.96), (68, 1.0)):
                lo, hi = U.fisher_interval(x[j], cov[j, j], z)
                row[f"{name}:fisher{lev}_lo"], row[f"{name}:fisher{lev}_hi"] = lo, hi
            if samp is not None:
                for lev in (95, 68):
                    lo, hi = U.percentile_interval(samp[:, j], lev / 100)
                    row[f"{name}:boot{lev}_lo"], row[f"{name}:boot{lev}_hi"] = lo, hi
        for c, peak in enumerate(PEAKS):
            p = pr.get((sep, seed, peak))
            if p is None:
                continue
            g, dev = np.asarray(p["grid"]), np.asarray(p["dev"], float)
            dmin = np.nanmin(dev)
            row[f"{peak}:profile_improved"] = float(p["f_best"] - dmin)
            for lev, level in ((95, U.LEVEL95), (68, U.LEVEL68)):
                lo, hi, olo, ohi = U.profile_interval(g, dev, level)
                row[f"{peak}:fwhm:profile{lev}_lo"], row[f"{peak}:fwhm:profile{lev}_hi"] = lo, hi
            fl = U.profile_flags(g, dev, 0.02, 1.5)
            for k, v in fl.items():
                row[f"{peak}:{k}"] = v
            row[f"{peak}:delta_at_truth"] = float(np.interp(np.log(W_TRUE), np.log(g), dev - dmin))
        # distinct solutions among the multi-start end points
        F = np.asarray(b["ms_f"], float)
        if F.size:
            W = np.asarray(b["ms_peaks"], float)[:, :, 2]
            row["ms_reached"] = int(np.sum(F - b["best_f"] <= 1.0))
            row["ms_n"] = int(F.size)
            # the base best fit counts as one of the solutions
            F = np.concatenate([[b["best_f"]], F])
            W = np.vstack([np.asarray(b["peaks"], float)[:, 2], W])
            for delta in (1.0, 3.84):
                cl = U.cluster_widths(F, W, delta, f_best=b["best_f"])
                ws = np.array([w for _, w, _ in cl])
                row[f"ms_clusters_{delta}"] = len(cl)
                row[f"ms_spread_{delta}"] = float(np.max(np.abs(ws / ws[0] - 1))) if len(ws) else np.nan
                for c, peak in enumerate(PEAKS):
                    row[f"ms_range_{delta}:{peak}"] = (float(ws[:, c].min()), float(ws[:, c].max()))
                row[f"ms_true_like_{delta}"] = bool(np.any(np.all(np.abs(ws / W_TRUE - 1) <= 0.05, axis=1)))
            row["ms_below_base"] = float(b["best_f"] - np.min(F))
            row["ms_best_true_like"] = bool(np.all(np.abs(np.asarray(b["peaks"])[:, 2] / W_TRUE - 1) <= 0.05))
        rows.append(row)
    return pd.DataFrame(rows), bs, pr, base


def s1_report(d):
    t = {}
    # profile flags and intervals
    lines = ["| separation | peak | flat | multimodal | open at a bound | open within the grid (×10) | "
             "95 % interval, median [min–max] relative width | Δdev at the true FWHM, median [max] | "
             "profile below the base fit |", "|---|---|---|---|---|---|---|---|---|"]
    for sep in SEPS:
        g = d[d.sep == sep]
        for p in PEAKS:
            if f"{p}:flat" not in g:
                continue
            wid = (g[f"{p}:fwhm:profile95_hi"] - g[f"{p}:fwhm:profile95_lo"]) / W_TRUE
            lines.append(f"| {sep:g} FWHM | {p} | {int(g[f'{p}:flat'].sum())} | {int(g[f'{p}:multimodal'].sum())} | "
                         f"{int(g[f'{p}:open_at_bound'].sum())} | {int(g[f'{p}:open_in_grid'].sum())} | "
                         f"{100 * wid.median():.0f} % [{100 * wid.min():.0f}–{100 * wid.max():.0f} %] | "
                         f"{g[f'{p}:delta_at_truth'].median():.2f} [{g[f'{p}:delta_at_truth'].max():.1f}] | "
                         f"{int((g[f'{p}:profile_improved'] > 1e-3).sum())} |")
    t["A_profile"] = "\n".join(lines)
    # coverage
    for lev in (95, 68):
        lines = ["| separation | peak | profile | bootstrap (percentile) | Fisher (curvature) |", "|---|---|---|---|---|"]
        for sep in SEPS:
            g = d[d.sep == sep]
            for p in PEAKS:
                cells = []
                for kind in ("profile", "boot", "fisher"):
                    lo, hi = g.get(f"{p}:fwhm:{kind}{lev}_lo"), g.get(f"{p}:fwhm:{kind}{lev}_hi")
                    if lo is None or lo.isna().all():
                        cells.append("–")
                        continue
                    ok = lo.notna() & hi.notna()
                    k = int(((lo <= W_TRUE) & (W_TRUE <= hi) & ok).sum())
                    cells.append(frac(k, int(ok.sum())))
                lines.append(f"| {sep:g} FWHM | {p} | " + " | ".join(cells) + " |")
        t[f"A_coverage{lev}"] = "\n".join(lines)
    # positions, heights (bootstrap and Fisher, 95 %)
    lines = ["| separation | parameter | bootstrap | Fisher | median bootstrap width (rel. to truth) | "
             "median Fisher width |", "|---|---|---|---|---|---|"]
    for sep in SEPS:
        g = d[d.sep == sep]
        for p in PEAKS:
            for k in ("x0", "height", "eta"):
                name = f"{p}:{k}"
                tr = g[f"{name}:true"]
                cells = []
                for kind in ("boot", "fisher"):
                    lo, hi = g.get(f"{name}:{kind}95_lo"), g.get(f"{name}:{kind}95_hi")
                    if lo is None:
                        cells.append("–")
                        continue
                    ok = lo.notna() & hi.notna()
                    cells.append(frac(int(((lo <= tr) & (tr <= hi) & ok).sum()), int(ok.sum())))
                scale = tr.abs() if k != "x0" else pd.Series(W_TRUE, index=tr.index)
                wb = ((g.get(f"{name}:boot95_hi") - g.get(f"{name}:boot95_lo")) / scale).median() \
                    if f"{name}:boot95_hi" in g else np.nan
                wf = ((g[f"{name}:fisher95_hi"] - g[f"{name}:fisher95_lo"]) / scale).median()
                unit = " (in FWHM)" if k == "x0" else ""
                lines.append(f"| {sep:g} FWHM | {name}{unit} | {cells[0]} | {cells[1]} | {wb:.2f} | {wf:.2f} |")
    t["A_other"] = "\n".join(lines)
    # interval widths and Fisher validity
    lines = ["| separation | peak | median 95 % width / truth: profile | bootstrap | Fisher | FWHM at a bound "
             "(best fit) | any parameter at a bound | Fisher condition number, median |", "|---|---|---|---|---|---|---|---|"]
    for sep in SEPS:
        g = d[d.sep == sep]
        for p in PEAKS:
            ws = []
            for kind in ("profile", "boot", "fisher"):
                hi, lo = g.get(f"{p}:fwhm:{kind}95_hi"), g.get(f"{p}:fwhm:{kind}95_lo")
                ws.append(f"{((hi - lo) / W_TRUE).median():.2f}" if hi is not None else "–")
            lines.append(f"| {sep:g} FWHM | {p} | " + " | ".join(ws) + f" | {int(g[f'{p}:fwhm:at_bound'].sum())} | "
                         f"{int((g.n_at_bound > 0).sum())} | {g.fisher_cond.median():.1e} |")
    t["A_widths"] = "\n".join(lines)
    # distinct solutions
    if "ms_clusters_1.0" in d:
        lines = ["| separation | multi-start ends within Δ ≤ 1 (median of 100) | datasets with ≥ 2 physically distinct "
                 "solutions, Δ ≤ 1 | same, Δ ≤ 3.84 | distinct solutions per dataset, Δ ≤ 3.84, median [max] | "
                 "width range among them (°), PbS(400) / ZnO(103), median | best fit within 5 % of the true "
                 "widths | a solution within 5 % of the true widths among Δ ≤ 3.84 | multi-start below the base fit "
                 "(datasets; max Δ) |", "|---|---|---|---|---|---|---|---|---|"]
        for sep in SEPS:
            g = d[d.sep == sep]
            lines.append(f"| {sep:g} FWHM | {g.ms_reached.median():.0f} | {int((g['ms_clusters_1.0'] >= 2).sum())}/{len(g)} | "
                         f"{int((g['ms_clusters_3.84'] >= 2).sum())}/{len(g)} | {g['ms_clusters_3.84'].median():.0f} "
                         f"[{g['ms_clusters_3.84'].max():.0f}] | " + " / ".join(
                             "{:.3f}–{:.3f}".format(np.median([r[0] for r in g[f'ms_range_3.84:{p}']]),
                                                     np.median([r[1] for r in g[f'ms_range_3.84:{p}']])) for p in PEAKS)
                         + f" | {int(g.ms_best_true_like.sum())}/{len(g)} | "
                         f"{int(g['ms_true_like_3.84'].sum())}/{len(g)} | "
                         f"{int((g.ms_below_base > 1e-3).sum())}; {g.ms_below_base.max():.2f} |")
        t["A_distinct"] = "\n".join(lines)
    return t


def median_seed(d, sep):
    g = d[d.sep == sep]
    err = {int(r.seed): max(abs(r[f"{p}:fwhm:fit"] / W_TRUE - 1) for p in PEAKS) for _, r in g.iterrows()}
    return U.seeds_by_quantile(err, (0.5,))[0], err


def corr_tables(d, bs, out_dir):
    t = {}
    short = ["P x0", "P h", "P w", "P η", "Z x0", "Z h", "Z w", "Z η", "b0", "b1", "b2"]
    rows = []
    for sep in SEPS:
        seed, err = median_seed(d, sep)
        s = bs.get((sep, seed))
        if s is None or len(s) < 3:
            continue
        X = s[:, :11]
        with np.errstate(invalid="ignore", divide="ignore"):
            C = np.corrcoef(X, rowvar=False)
        sd = X.std(axis=0)
        C[sd == 0, :] = np.nan
        C[:, sd == 0] = np.nan
        lines = [f"Separation {sep:g} FWHM, seed {seed} (max FWHM error {100 * err[seed]:.1f} %), B = {len(s)}:", "",
                 "| | " + " | ".join(short) + " |", "|---|" + "---|" * 11]
        for i in range(11):
            lines.append(f"| **{short[i]}** | " + " | ".join("–" if not np.isfinite(C[i, j]) else
                                                             ("1" if i == j else f"{C[i, j]:+.2f}") for j in range(11)) + " |")
        t[f"A_corr_{sep:g}"] = "\n".join(lines)
        for i in range(11):
            for j in range(11):
                rows.append(dict(sep=sep, seed=seed, a=S1_NAMES[i], b=S1_NAMES[j], r=C[i, j]))
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "s1_bootstrap_correlations.csv"), index=False, lineterminator="\n")
    return t


# ------------------------------------------------------------------ study 2
PH = ("ZnO", "PbS")


def s2_tables(src, out_dir):
    base = load(src, "s2_base")
    boot = load(src, "s2_boot")
    rows = []
    for r in base:
        ph, tr = np.asarray(r["phase"]), np.asarray(r["phase_true"])
        cov = np.asarray(r["cov_phase"])
        row = dict(seed=r["seed"], best_f=r["best_f"], fisher_ok=r["fisher_ok"], cond=r["fisher_cond"],
                   n_at_bound=int(np.sum(r["at_bound"])))
        for k, name in enumerate(PH):
            for j, q in enumerate(("D", "eps")):
                i = 3 * k + j
                row[f"{name}_{q}"], row[f"{name}_{q}_true"] = ph[k, j], tr[k, j]
                row[f"{name}_{q}_se"] = np.sqrt(cov[i, i]) if cov[i, i] >= 0 else np.nan
                row[f"{name}_{q}_lo"], row[f"{name}_{q}_hi"] = U.fisher_interval(ph[k, j], cov[i, i])
            c = cov[3 * k:3 * k + 2, 3 * k:3 * k + 2]
            row[f"{name}_corr_fisher"] = c[0, 1] / np.sqrt(c[0, 0] * c[1, 1]) if c[0, 0] > 0 and c[1, 1] > 0 else np.nan
        rows.append(row)
    d = pd.DataFrame(rows).sort_values("seed")
    d.to_csv(os.path.join(out_dir, "s2_fisher.csv"), index=False, lineterminator="\n")
    t = {}
    lines = ["| quantity | true | fitted, median [min–max] | Fisher SE, median (rel.) | 95 % Fisher coverage | "
             "D–ε correlation (Fisher), median [min–max] |", "|---|---|---|---|---|---|"]
    for name in PH:
        for q in ("D", "eps"):
            tr = d[f"{name}_{q}_true"].iloc[0]
            cov_k = int(((d[f"{name}_{q}_lo"] <= tr) & (tr <= d[f"{name}_{q}_hi"])).sum())
            fmt = "{:.1f}" if q == "D" else "{:.2e}"
            corr = d[f"{name}_corr_fisher"]
            lines.append(f"| {name} {'D (nm)' if q == 'D' else 'ε'} | {fmt.format(tr)} | {fmt.format(d[f'{name}_{q}'].median())} "
                         f"[{fmt.format(d[f'{name}_{q}'].min())}–{fmt.format(d[f'{name}_{q}'].max())}] | "
                         f"{fmt.format(d[f'{name}_{q}_se'].median())} ({100 * (d[f'{name}_{q}_se'] / tr).median():.1f} %) | "
                         f"{frac(cov_k, len(d))} | "
                         + (f"{corr.median():+.3f} [{corr.min():+.3f}, {corr.max():+.3f}]" if q == "D" else "") + " |")
    t["B_fisher"] = "\n".join(lines)
    if boot:
        bd = pd.DataFrame([dict(seed=r["seed"], b=r["b"], f=r["f"], **{f"{n}_{q}": np.asarray(r["phase"])[k, j]
                                for k, n in enumerate(PH) for j, q in enumerate(("D", "eps"))}) for r in boot])
        bd.to_csv(os.path.join(out_dir, "s2_bootstrap.csv"), index=False, lineterminator="\n")
        err = {int(r.seed): float(np.max(np.abs([(r[f"{n}_{q}"] - r[f"{n}_{q}_true"]) / r[f"{n}_{q}_true"]
                                                  for n in PH for q in ("D", "eps")]))) for _, r in d.iterrows()}
        chosen = U.seeds_by_quantile(err)
        lines = ["| seed (error rank) | B | quantity | fit | bootstrap 95 % | Fisher 95 % | bootstrap SD / Fisher SE | "
                 "true inside: bootstrap / Fisher | D–ε correlation: bootstrap / Fisher |", "|---|---|---|---|---|---|---|---|---|"]
        ranks = {s: i for i, s in enumerate(sorted(err, key=lambda s: (err[s], s)))}
        for seed in [s for s in chosen if s in set(bd.seed)]:
            g, r = bd[bd.seed == seed], d[d.seed == seed].iloc[0]
            for name in PH:
                cb = np.corrcoef(g[f"{name}_D"], g[f"{name}_eps"])[0, 1]
                for q in ("D", "eps"):
                    tr = r[f"{name}_{q}_true"]
                    lo, hi = U.percentile_interval(g[f"{name}_{q}"])
                    fmt = "{:.1f}" if q == "D" else "{:.2e}"
                    ratio = g[f"{name}_{q}"].std(ddof=1) / r[f"{name}_{q}_se"]
                    lines.append(f"| {seed} ({ranks[seed] + 1}/30) | {len(g)} | {name} {'D' if q == 'D' else 'ε'} | "
                                 f"{fmt.format(r[f'{name}_{q}'])} | {fmt.format(lo)}–{fmt.format(hi)} | "
                                 f"{fmt.format(r[f'{name}_{q}_lo'])}–{fmt.format(r[f'{name}_{q}_hi'])} | {ratio:.2f} | "
                                 f"{'yes' if lo <= tr <= hi else 'no'} / {'yes' if r[f'{name}_{q}_lo'] <= tr <= r[f'{name}_{q}_hi'] else 'no'} | "
                                 + (f"{cb:+.3f} / {r[f'{name}_corr_fisher']:+.3f}" if q == "D" else "") + " |")
        t["B_boot"] = "\n".join(lines)
    return t, d


# ------------------------------------------------------------------ study 3
def s3_tables(src, out_dir):
    base = {(r["eu"], r["seed"]): r for r in load(src, "s3_base")}
    bs = {}
    for r in load(src, "s3_boot"):
        bs.setdefault((r["eu"], r["seed"]), []).append(r["x"][:2])
    rows = []
    for (eu, seed), r in sorted(base.items()):
        x, tr, cov = np.asarray(r["x"]), np.asarray(r["truth"]), np.asarray(r["cov"])
        row = dict(eu=eu, seed=seed, Eg=x[0], Eu=x[1], Eg_true=tr[0], Eu_true=tr[1], n_at_bound=int(np.sum(r["at_bound"])),
                   corr_fisher=cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1]) if cov[0, 0] > 0 and cov[1, 1] > 0 else np.nan)
        for i, q in enumerate(("Eg", "Eu")):
            row[f"{q}_fisher_lo"], row[f"{q}_fisher_hi"] = U.fisher_interval(x[i], cov[i, i])
            row[f"{q}_se"] = np.sqrt(cov[i, i])
        s = np.asarray(bs.get((eu, seed), []), float)
        row["B"] = len(s)
        if len(s) >= 3:
            for i, q in enumerate(("Eg", "Eu")):
                row[f"{q}_boot_lo"], row[f"{q}_boot_hi"] = U.percentile_interval(s[:, i])
                row[f"{q}_boot_sd"] = s[:, i].std(ddof=1)
            row["corr_boot"] = np.corrcoef(s[:, 0], s[:, 1])[0, 1]
        rows.append(row)
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(out_dir, "s3_intervals.csv"), index=False, lineterminator="\n")
    lines = ["| Eu (meV) | quantity | 95 % coverage: bootstrap | Fisher | median SE: bootstrap SD / Fisher (meV) | "
             "Eg–Eu correlation: bootstrap / Fisher, median |", "|---|---|---|---|---|---|"]
    for eu in sorted(d.eu.unique()):
        g = d[d.eu == eu]
        for q in ("Eg", "Eu"):
            cells = []
            for kind in ("boot", "fisher"):
                lo, hi = g.get(f"{q}_{kind}_lo"), g.get(f"{q}_{kind}_hi")
                if lo is None:
                    cells.append("–")
                    continue
                ok = lo.notna() & hi.notna()
                tr = g[f"{q}_true"]
                cells.append(frac(int(((lo <= tr) & (tr <= hi) & ok).sum()), int(ok.sum())))
            bsd = 1e3 * g[f"{q}_boot_sd"].median() if f"{q}_boot_sd" in g else np.nan
            lines.append(f"| {1e3 * eu:.0f} | {q} | {cells[0]} | {cells[1]} | {bsd:.2f} / {1e3 * g[f'{q}_se'].median():.2f} | "
                         + (f"{g.corr_boot.median():+.2f} / {g.corr_fisher.median():+.2f}" if q == "Eg" and "corr_boot" in g else "") + " |")
    return {"C": "\n".join(lines)}, d


# ------------------------------------------------------------------ study 8
def _s8_quantities(d, pattern_col):
    """Per (separation, cluster, replicate): free-pair widths and the paired deviance difference
    (Caglioti-constrained minus free pair), the quantity behind the Study 8 paired tests. In the
    constrained model the widths come from the calibration, so they are not fitted quantities."""
    free = d[d.model == "free pair"].set_index(["sep_factor", pattern_col, "rep"])
    cag = d[d.model == "Caglioti-constrained pair"].set_index(["sep_factor", pattern_col, "rep"])
    q = free[["PbS_fwhm_fit", "ZnO_fwhm_fit"]].copy()
    q["dev_diff"] = cag["dev"] - free["dev"]
    return q.reset_index()


S8_Q = (("PbS_fwhm_fit", "free pair: PbS(400) FWHM (°)", "{:.4f}"), ("ZnO_fwhm_fit", "free pair: ZnO(103) FWHM (°)", "{:.4f}"),
        ("dev_diff", "deviance, constrained − free", "{:.1f}"))


def s8_tables(src, out_dir):
    recs = load(src, "s8_icc")
    if not recs:
        return {}, None
    d = pd.DataFrame(recs)
    d.to_csv(os.path.join(out_dir, "s8_icc_fits.csv"), index=False, lineterminator="\n")
    q = _s8_quantities(d, "pattern")
    s8 = pd.read_csv(os.path.join(ROOT, "results", "revision", "study8.csv"))
    s8 = s8[s8.method == "MS-TRF"].assign(pattern=0)
    q8 = _s8_quantities(s8, "pattern")
    rows = []
    lines = ["| separation | quantity | ICC [95 % bootstrap over patterns] | SD between patterns | SD within a pattern | "
             "Study 8: SD across its 30 replicates | design effect (m = 30) | effective n of the 30 replicates |",
             "|---|---|---|---|---|---|---|---|"]
    rng = np.random.default_rng(2026)
    for sep in sorted(q.sep_factor.unique()):
        g = q[q.sep_factor == sep]
        pats = np.sort(g.pattern.unique())
        for col, label, fmt in S8_Q:
            ic = U.icc_oneway(g[col], g.pattern)
            vals = {p_: g[g.pattern == p_][col].to_numpy() for p_ in pats}
            boot_icc = []
            for _ in range(1000):  # resample patterns (the clusters) with replacement
                pick = rng.choice(pats, len(pats))
                boot_icc.append(U.icc_oneway(np.concatenate([vals[p_] for p_ in pick]),
                                             np.concatenate([np.full(len(vals[p_]), i) for i, p_ in enumerate(pick)]))["icc"])
            lo, hi = U.percentile_interval(boot_icc)
            de = U.design_effect(ic["icc"], 30)
            de_hi = U.design_effect(hi, 30)
            sd30 = q8[q8.sep_factor == sep][col].std(ddof=1)
            rows.append(dict(sep=sep, quantity=col, **ic, icc_lo=lo, icc_hi=hi, design_effect=de, n_eff=30 / de,
                             n_eff_low=30 / de_hi, sd_study8=sd30, mean_study8=q8[q8.sep_factor == sep][col].mean(),
                             mean_sim=g[col].mean()))
            lines.append(f"| {sep:g} FWHM | {label} | {ic['icc']:.2f} [{lo:.2f}, {hi:.2f}] | "
                         f"{fmt.format(np.sqrt(ic['var_between']))} | {fmt.format(np.sqrt(ic['var_within']))} | "
                         f"{fmt.format(sd30)} | {de:.1f} | {30 / de:.1f} [{30 / de_hi:.1f}–{30 / U.design_effect(lo, 30):.1f}] |")
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(out_dir, "s8_icc.csv"), index=False, lineterminator="\n")
    return {"D": "\n".join(lines), "D_recovery": s8_recovery(d, s8, q)}, out


def s8_recovery(d, s8, q):
    """Study 8 outcomes on its one pattern against the same outcomes over independently redrawn patterns."""
    lines = ["| separation | free-pair recovery: Study 8 (1 pattern) | redrawn patterns, all fits | per pattern (of reps), "
             "min / median / max | patterns with none recovered | constrained worse than free (deviance): Study 8 | "
             "redrawn: fits / patterns (pattern mean) |", "|---|---|---|---|---|---|---|"]
    q8 = _s8_quantities(s8, "pattern")
    for sep in sorted(q.sep_factor.unique()):
        f8 = s8[(s8.sep_factor == sep) & (s8.model == "free pair")]
        f = d[(d.sep_factor == sep) & (d.model == "free pair")]
        per = f.groupby("pattern").recovered.sum()
        m = int(f.groupby("pattern").size().max())
        g, g8 = q[q.sep_factor == sep], q8[q8.sep_factor == sep]
        pm = g.groupby("pattern").dev_diff.mean()
        lines.append(f"| {sep:g} FWHM | {frac(int(f8.recovered.sum()), len(f8))} | {frac(int(f.recovered.sum()), len(f))} | "
                     f"{per.min()} / {per.median():g} / {per.max()} of {m} | {int((per == 0).sum())}/{len(per)} | "
                     f"{int((g8.dev_diff > 0).sum())}/{len(g8)} | {int((g.dev_diff > 0).sum())}/{len(g)} / "
                     f"{int((pm > 0).sum())}/{len(pm)} |")
    return "\n".join(lines)


# ------------------------------------------------------------------ figure
ZOOM = (0.14, 0.27)  # linear zoom for the 1 and 2 FWHM rows


def figure(d, bs, pr, base, fig_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import figures as F
    cols = {PEAKS[0]: F.S1, PEAKS[1]: F.S2}
    fig, axes = plt.subplots(3, 2, figsize=(3.4, 5.0), gridspec_kw=dict(width_ratios=[1.1, 1], hspace=0.62, wspace=0.55))
    fs = 6.5
    for i, sep in enumerate(SEPS):
        seed, err = median_seed(d, sep)
        ax = axes[i, 0]
        for p in PEAKS:
            r = pr.get((sep, seed, p))
            if r is None:
                continue
            g, dev = np.asarray(r["grid"]), np.asarray(r["dev"], float)
            ax.plot(g, dev - np.nanmin(dev), "-o", color=cols[p], ms=2.2, lw=1.2, label=p)
        for lev, ls in ((U.LEVEL68, ":"), (U.LEVEL95, "--")):
            ax.axhline(lev, color=F.INK2, lw=0.7, ls=ls)
        ax.axvline(W_TRUE, color=F.INK, lw=0.8)
        if i == 0:
            ax.set_xscale("log")
            ax.set_xlim(0.02, 1.5)
        else:
            ax.set_xlim(*ZOOM)
        ax.set_ylim(0, 12)
        ax.set_ylabel("Δ deviance", fontsize=fs)
        ax.set_title(f"({'ace'[i]}) {sep:g} FWHM, seed {seed}", fontsize=fs + 0.5, loc="left", color=F.INK)
        ax.tick_params(labelsize=fs - 0.5)
        if i == 2:
            ax.set_xlabel("FWHM (°)", fontsize=fs)
        if i == 0:
            ax.legend(fontsize=5.5, loc="upper right", handlelength=1.4, frameon=False)
            ax.text(0.022, U.LEVEL95 + 0.3, "3.84", fontsize=5.5, color=F.INK2)
            ax.text(0.022, U.LEVEL68 + 0.3, "1", fontsize=5.5, color=F.INK2)
        ax = axes[i, 1]
        s = bs.get((sep, seed))
        if s is not None:
            ax.plot(s[:, 2], s[:, 6], "o", ms=1.6, color=F.S3, alpha=0.6, mew=0, label="bootstrap refits")
        b = base[(sep, seed)]
        pk = np.asarray(b["peaks"])
        ax.plot(pk[0, 2], pk[1, 2], "s", ms=3.5, color=F.INK, label="best fit")
        ax.plot(W_TRUE, W_TRUE, "x", ms=5, color=F.S2, mew=1.4, label="truth")
        if i == 0:
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(0.018, 1.6)
            ax.set_ylim(0.018, 1.6)
        else:
            ax.set_xlim(*ZOOM)
            ax.set_ylim(*ZOOM)
            ax.set_aspect("equal")
        ax.set_ylabel("ZnO FWHM (°)", fontsize=fs, labelpad=1)
        ax.set_title(f"({'bdf'[i]}) bootstrap, B = {0 if s is None else len(s)}", fontsize=fs + 0.5, loc="left", color=F.INK)
        ax.tick_params(labelsize=fs - 0.5)
        if i == 2:
            ax.set_xlabel("PbS FWHM (°)", fontsize=fs)
        if i == 0:
            ax.legend(fontsize=5.2, loc="upper left", handlelength=1.0, frameon=False, borderaxespad=0.1)
    os.makedirs(os.path.dirname(fig_path), exist_ok=True)
    fig.savefig(fig_path, bbox_inches="tight", dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default=os.path.join(ROOT, "results", "revision", "uncertainty"))
    ap.add_argument("--figures", default=os.path.join(ROOT, "figures", "revision"))
    a = ap.parse_args()
    out_dir = os.path.join(a.src, "analysis")
    os.makedirs(out_dir, exist_ok=True)
    d, bs, pr, base = s1_tables(a.src)
    d.to_csv(os.path.join(out_dir, "s1_intervals.csv"), index=False, lineterminator="\n")
    tables = {**s1_report(d), **corr_tables(d, bs, out_dir)}
    t2, _ = s2_tables(a.src, out_dir)
    t3, _ = s3_tables(a.src, out_dir)
    t8, _ = s8_tables(a.src, out_dir)
    tables.update({**t2, **t3, **t8})
    rep = os.path.join(a.src, "UNCERTAINTY_REPORT.md")
    if os.path.exists(rep):
        fill_report(rep, tables)
    figure(d, bs, pr, base, os.path.join(a.figures, "fig_uncertainty.png"))
    return tables


if __name__ == "__main__":
    for k, v in main().items():
        print(f"== {k}\n{v}\n")
