"""Pilot benchmark (small number of seeds; the full study uses 30 independent runs).

Study 1  overlapping pair PbS(400)/ZnO(103), fitted alone ("free" widths),
         as a function of peak separation in FWHM units.
Study 2  whole ZnO+PbS pattern with three width models (free / shared_eta / wh).
Study 3  absorption edge: conventional tangent Tauc vs joint Tauc-Urbach fit.
Study 4  XRD misspecification: effects in the data the WH model lacks, naive vs remedied fit.
Study 5  edge misspecification: exciton, fringes, scattering, wrong Tauc exponent.

Usage:  python examples/pilot.py study1|study2|study3|study4|study5 [n_seeds] [budget]
Writes results/<study>.csv
"""
import csv
import os
import sys
from multiprocessing import Pool

# One BLAS thread per worker; must be set before numpy is imported (workers re-import
# this module and inherit the environment). Without it, 12 workers x ~23 OpenBLAS
# threads oversubscribe the CPU.
for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")
# one worker per physical core (hyperthreads do not help this numpy-bound load)
N_PROCS = int(os.environ.get("THINFIT_PROCS", max((os.cpu_count() or 2) // 2, 1)))

import numpy as np  # noqa: E402
from scipy.stats import chi2 as chi2_dist  # noqa: E402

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


LAB = synth.LAB_INSTRUMENT
ALL_EFFECTS = dict(hump=150.0, instrument=LAB, d_c_axis=150.0, asymmetry=0.25)
# scenario -> (distortions in the data, {fit_type: options of the fitted WH model})
STUDY4 = {
    "S0 clean": ({}, {"naive": {}}),
    "S1 hump": (dict(hump=150.0), {"naive": {}, "remedy": dict(bg_order=6)}),
    "S2 instrument": (dict(instrument=LAB), {"naive": {}, "remedy": dict(instrument=LAB)}),
    "S3 anisotropy": (dict(d_c_axis=150.0), {"naive": {}, "remedy": dict(split_00l=True)}),
    "S4 asymmetry": (dict(asymmetry=0.25), {"naive": {}}),
    "S5 combined": (ALL_EFFECTS, {"naive": {},
                                  "remedy": dict(bg_order=6, instrument=LAB, split_00l=True)}),
}


def _gof(chi2, n, dim):
    """Reduced chi2 and the p-value of chi2 under a correct model (small p flags misfit)."""
    dof = max(n - dim, 1)
    return chi2 / dof, float(chi2_dist.sf(chi2, dof))


def task_study4(args):
    scen, fit_type, seed, budget = args
    distort, fits = STUDY4[scen]
    data = synth.distorted_pattern(seed=seed, **distort)
    model = synth.pattern_model(data, **fits[fit_type])
    truth = synth.pattern_truth(data, model)
    res = run("CMA-ES+TRF", model, budget, seed=seed)
    chi2_red, pval = _gof(res.f, len(model.y), model.dim)
    row = dict(scenario=scen, fit_type=fit_type, seed=seed, dim=model.dim, chi2=res.f,
               chi2_red=chi2_red, chi2_pvalue=pval, chi2_true=model.objective(truth),
               evals=res.evals, seconds=round(res.seconds, 2))
    ph = model.phase_params(res.x)
    for k, name in enumerate(("ZnO", "PbS")):
        d_true, eps_true = data["size_nm"][k], data["strain"][k]
        row.update({f"{name}_D_fit": ph[k, 0], f"{name}_D_true": d_true,
                    f"{name}_D_rel_err": (ph[k, 0] - d_true) / d_true,
                    f"{name}_eps_fit": ph[k, 1], f"{name}_eps_true": eps_true,
                    f"{name}_eps_rel_err": (ph[k, 1] - eps_true) / eps_true})
    if model.n_phases == 3:  # ZnO (00l) fitted as its own phase
        row["ZnO00l_D_fit"], row["ZnO00l_eps_fit"] = ph[2, 0], ph[2, 1]
    widths = model.peak_params(res.x)[:, 2]  # sample FWHM, instrument excluded
    for lab in ("PbS(400)", "ZnO(103)"):
        i = data["labels"].index(lab)
        w_true = data["true_fwhm_sample"][i]
        row[f"{lab}_fwhm_fit"], row[f"{lab}_fwhm_true"] = widths[i], w_true
        row[f"{lab}_fwhm_rel_err"] = (widths[i] - w_true) / w_true
    return row


# scenario -> (generator options, {fit_type: model options}); every scenario also gets the tangent
STUDY5 = {
    "E0 clean": ({}, {"joint_base": {}}),
    "E1 exciton": (dict(exciton=(0.25, -0.03, 0.04)),
                   {"joint_base": {}, "joint_extended": dict(fit_exciton=True)}),
    "E2 fringes": (dict(fringes=(0.03, 800)), {"joint_base": {}}),
    "E3 scatter": (dict(scatter=0.3), {"joint_base": {}, "joint_extended": dict(fit_scatter=True)}),
    "E4 indirect": (dict(m=2.0, eg=3.27), {"joint_m0.5": dict(fit_m=0.5), "joint_m2": dict(fit_m=2.0)}),
}


def task_study5(args):
    scen, seed, budget = args
    gen, fits = STUDY5[scen]
    rows = []
    base = dict(scenario=scen, seed=seed)
    model, truth, _ = synth.absorption_edge(seed=seed, **gen)
    eg_true, eu_true = truth[0], truth[1]

    def errs(eg, eu):
        return dict(eg_fit=eg, eg_true=eg_true, eg_err_meV=(eg - eg_true) * 1000, eu_fit=eu,
                    eu_true=eu_true, eu_err_pct=(eu - eu_true) / eu_true * 100)

    # conventional analysis assumes a direct gap (m = 1/2), as in study 3
    eg_c = classic_tauc(model.E, model.y, m=0.5)
    eu_c = classic_urbach(model.E, model.y - model.y.min(), eg_c)
    rows.append(dict(base, fit_type="tangent", fit_m=0.5, **errs(eg_c, eu_c), evals=0))
    for fit_type, opts in fits.items():
        model, _, _ = synth.absorption_edge(seed=seed, **gen, **opts)  # same noise, same seed
        res = run("MS-TRF", model, budget, seed=seed)
        chi2_red, pval = _gof(res.f, len(model.y), model.dim)
        rows.append(dict(base, fit_type=fit_type, fit_m=model.m, **errs(res.x[0], res.x[1]),
                         dim=model.dim, chi2=res.f, chi2_red=chi2_red, chi2_pvalue=pval,
                         bic=model.bic(res.x), evals=res.evals, seconds=round(res.seconds, 2)))
    if scen.startswith("E4"):  # exponent selection: lower BIC wins
        joint = [r for r in rows if r["fit_type"].startswith("joint")]
        best = min(joint, key=lambda r: r["bic"])
        for r in joint:
            r["bic_selected"] = r is best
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
    with Pool(N_PROCS) as pool:
        if study == "study1":
            budget = int(sys.argv[3]) if len(sys.argv) > 3 else 15000
            jobs = [(s, k, m, budget) for s in (0.5, 1.0, 2.0) for k in range(n_seeds) for m in XRD_METHODS]
            rows = add_best_known(pool.map(task_study1, jobs), ["separation_fwhm", "seed"])
        elif study == "study2":
            budget = int(sys.argv[3]) if len(sys.argv) > 3 else 30000
            jobs = [(wm, k, m, budget) for wm in ("free", "shared_eta", "wh")
                    for k in range(n_seeds) for m in XRD_METHODS]
            rows = add_best_known(pool.map(task_study2, jobs, chunksize=1), ["width_model", "seed"])
        elif study == "study4":
            budget = int(sys.argv[3]) if len(sys.argv) > 3 else 30000
            jobs = [(sc, ft, k, budget) for sc, (_, fits) in STUDY4.items() for ft in fits
                    for k in range(n_seeds)]
            rows = pool.map(task_study4, jobs, chunksize=1)
        elif study == "study5":
            budget = int(sys.argv[3]) if len(sys.argv) > 3 else 8000
            jobs = [(sc, k, budget) for sc in STUDY5 for k in range(n_seeds)]
            rows = [r for group in pool.map(task_study5, jobs, chunksize=1) for r in group]
        else:
            budget = int(sys.argv[3]) if len(sys.argv) > 3 else 5000
            jobs = [(eu, k, budget) for eu in (0.03, 0.08, 0.15) for k in range(n_seeds)]
            rows = [r for group in pool.map(task_study3, jobs) for r in group]
    write(rows, study)
