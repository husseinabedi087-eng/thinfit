"""Pilot benchmark (small number of seeds; the full study uses 30 independent runs).

Study 1  overlapping pair PbS(400)/ZnO(103), fitted alone ("free" widths),
         as a function of peak separation in FWHM units.
Study 2  whole ZnO+PbS pattern with three width models (free / shared_eta / wh).
Study 3  absorption edge: conventional tangent Tauc vs joint Tauc-Urbach fit.

Usage:  python examples/pilot.py study1|study2|study3 [n_seeds] [budget]
Writes results/<study>.csv
"""
import csv
import os
import sys
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from thinfit import synth, run, metrics, classic_tauc, classic_urbach  # noqa: E402

XRD_METHODS = ["MS-TRF", "DE", "PSO", "GWO", "CMA-ES", "CMA-ES+TRF"]
EDGE_METHODS = ["MS-TRF", "DE", "CMA-ES"]
OUT = os.path.join(os.path.dirname(__file__), "..", "results")


def _xrd_row(model, truth, res, extra):
    rec = metrics.xrd_recovery(model, res.x, truth)
    row = dict(extra, method=res.method, chi2=res.f, chi2_true=model.objective(truth),
               chi2_red=model.reduced_chi2(res.x), evals=res.evals, seconds=round(res.seconds, 2),
               max_fwhm_rel_err=float(rec["fwhm_rel_err"].max()),
               max_pos_err_deg=float(rec["pos_err_deg"].max()),
               recovered=metrics.recovered(model, res.x, truth))
    # the two overlapping peaks, wherever they sit in the model
    for lab in ("PbS(400)", "ZnO(103)"):
        if lab in model.labels:
            i = model.labels.index(lab)
            fit_w = model.peak_params(res.x)[i, 2]
            true_w = model.peak_params(truth)[i, 2]
            row[f"{lab}_fwhm_rel_err"] = abs(fit_w - true_w) / true_w
    if model.width_model == "wh":
        ph_fit, ph_true = model.phase_params(res.x), model.phase_params(truth)
        for k, name in enumerate(("ZnO", "PbS")):
            row[f"{name}_D_fit"], row[f"{name}_D_true"] = ph_fit[k, 0], ph_true[k, 0]
            row[f"{name}_eps_fit"], row[f"{name}_eps_true"] = ph_fit[k, 1], ph_true[k, 1]
    return row


def task_study1(args):
    sep, seed, method, budget = args
    model, truth, _ = synth.overlap_pair(separation_fwhm=sep, seed=seed)
    res = run(method, model, budget, seed=seed)
    return _xrd_row(model, truth, res, dict(separation_fwhm=sep, seed=seed))


def task_study2(args):
    wm, seed, method, budget = args
    model, truth, _ = synth.full_pattern(width_model=wm, seed=seed)
    res = run(method, model, budget, seed=seed)
    return _xrd_row(model, truth, res, dict(width_model=wm, dim=model.dim, seed=seed))


def task_study3(args):
    eu, seed, budget = args
    model, truth, _ = synth.absorption_edge(eu=eu, seed=seed)
    rows = []
    eg_c = classic_tauc(model.E, model.y, m=0.5)
    eu_c = classic_urbach(model.E, model.y - model.y.min(), eg_c)
    rows.append(dict(eu_true=eu, seed=seed, method="Tangent (conventional)", eg_fit=eg_c,
                     eu_fit=eu_c, eg_true=truth[0], chi2=np.nan, evals=0))
    for m in EDGE_METHODS:
        res = run(m, model, budget, seed=seed)
        rows.append(dict(eu_true=eu, seed=seed, method=res.method, eg_fit=res.x[0], eu_fit=res.x[1],
                         eg_true=truth[0], chi2=res.f, evals=res.evals))
    return rows


def add_best_known(rows, keys):
    """Delta chi2 relative to the best value any method reached on the same dataset."""
    best = {}
    for r in rows:
        k = tuple(r[q] for q in keys)
        best[k] = min(best.get(k, np.inf), r["chi2"])
    for r in rows:
        r["delta_chi2"] = r["chi2"] - best[tuple(r[q] for q in keys)]
        r["reached_min"] = metrics.reached_minimum(r["chi2"], best[tuple(r[q] for q in keys)])
    return rows


def write(rows, name):
    os.makedirs(OUT, exist_ok=True)
    fields = []
    for r in rows:
        fields += [k for k in r if k not in fields]
    path = os.path.join(OUT, f"{name}.csv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print("wrote", path, len(rows), "rows")


if __name__ == "__main__":
    study = sys.argv[1]
    n_seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    with Pool(os.cpu_count()) as pool:
        if study == "study1":
            budget = int(sys.argv[3]) if len(sys.argv) > 3 else 15000
            jobs = [(s, k, m, budget) for s in (0.5, 1.0, 2.0) for k in range(n_seeds) for m in XRD_METHODS]
            rows = add_best_known(pool.map(task_study1, jobs), ["separation_fwhm", "seed"])
        elif study == "study2":
            budget = int(sys.argv[3]) if len(sys.argv) > 3 else 30000
            jobs = [(wm, k, m, budget) for wm in ("free", "shared_eta", "wh")
                    for k in range(n_seeds) for m in XRD_METHODS]
            rows = add_best_known(pool.map(task_study2, jobs, chunksize=1), ["width_model", "seed"])
        else:
            budget = int(sys.argv[3]) if len(sys.argv) > 3 else 5000
            jobs = [(eu, k, budget) for eu in (0.03, 0.08, 0.15) for k in range(n_seeds)]
            rows = [r for group in pool.map(task_study3, jobs) for r in group]
    write(rows, study)
