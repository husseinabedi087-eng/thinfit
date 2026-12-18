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
from thinfit import synth, run, metrics, classic_tauc, classic_urbach, stream_seeds  # noqa: E402
from thinfit.xrd import XRDModel  # noqa: E402
import envinfo  # noqa: E402

XRD_METHODS = ["MS-TRF", "DE", "PSO", "GWO", "CMA-ES", "CMA-ES+TRF"]
EDGE_METHODS = ["MS-TRF", "DE", "CMA-ES"]
OUT = os.path.join(os.path.dirname(__file__), "..", "results")


def _xrd_row(model, truth, res, extra):
    rec = metrics.xrd_recovery(model, res.x, truth)
    row = dict(extra, method=res.method, chi2=res.f, chi2_true=model.objective(truth),
               chi2_red=model.reduced_chi2(res.x), evals=res.evals, evals_used=res.evals,
               seconds=round(res.seconds, 2),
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


# One fit per call (fit_*), so a long run can store and resume fit by fit;
# task_* wrap them for Pool.map with the argument tuples used by the pilot.
#
# legacy_methods: True reproduces the original CMA-ES+TRF (stops after one TRF run) and CMA-ES
# (one pycma seed for all IPOP restarts); False (default) fills the hybrid's budget with TRF
# restarts and draws a fresh pycma seed per restart (see thinfit.optimizers.run).
# independent_streams: True (default for new runs) draws the data and the optimizer from the
# two children of SeedSequence(seed); False reproduces the original runs, where both used
# default_rng(seed) and therefore the same stream (see thinfit.optimizers.stream_seeds).
# details: optional dict, filled with the per-fit record for the side file (best-fit vector in
# physical units, convergence history, restart counts); see fit_details.
def param_names(model):
    """Names of the entries of a model's parameter vector (physical units)."""
    if isinstance(model, XRDModel):
        per_peak = {"free": ["x0", "height", "fwhm", "eta"], "shared_eta": ["x0", "height", "fwhm"],
                    "wh": ["x0", "height"]}.get(model.width_model, ["x0", "height", "fwhm", "eta"])
        if model.per_peak == 3 and model.width_model == "free":  # CagliotiPairModel: [x0, h, eta]
            per_peak = ["x0", "height", "eta"]
        per_phase = {"free": [], "shared_eta": ["eta"], "wh": ["D", "eps", "eta"]}[model.width_model]
        if model.per_phase == 0:
            per_phase = []
        names = [f"{lab}:{k}" for lab in model.labels for k in per_peak]
        names += [f"phase{p}:{k}" for p in range(model.n_phases) for k in per_phase]
        return names + [f"bg{i}" for i in range(model.n_bg)]
    return list(getattr(model, "labels", [f"p{i}" for i in range(model.dim)]))


def fit_details(details, res, model, budget):
    """Fill `details` (if given) with the per-fit record for the side file."""
    if details is None:
        return
    details.update(method=res.method, budget=int(budget), evals_used=int(res.evals),
                   best_f=float(res.f), seconds=float(res.seconds),
                   x=[float(v) for v in res.x], x_names=param_names(model),
                   history=[[int(e), float(f)] for e, f in res.history],
                   ms_trf_restarts=int(res.info.get("ms_trf_restarts", 0)),
                   trf_runs=int(res.info.get("trf_runs", 0)),
                   cma_restarts=len(res.info.get("cma_popsizes", [])),
                   cma_popsizes=[int(v) for v in res.info.get("cma_popsizes", [])],
                   cma_seeds=[int(v) for v in res.info.get("cma_seeds", [])])


def fit_study1(sep, seed, method, budget, objective_type="neyman", independent_streams=True,
               legacy_methods=False, details=None):
    data_seed, opt_seed = stream_seeds(seed, independent_streams)
    model, truth, _ = synth.overlap_pair(separation_fwhm=sep, seed=data_seed, objective_type=objective_type)
    res = run(method, model, budget, seed=opt_seed, legacy=legacy_methods)
    fit_details(details, res, model, budget)
    return _xrd_row(model, truth, res, dict(separation_fwhm=sep, seed=seed))


def fit_study2(wm, seed, method, budget, objective_type="neyman", independent_streams=True,
               legacy_methods=False, details=None):
    data_seed, opt_seed = stream_seeds(seed, independent_streams)
    model, truth, _ = synth.full_pattern(width_model=wm, seed=data_seed, objective_type=objective_type)
    res = run(method, model, budget, seed=opt_seed, legacy=legacy_methods)
    fit_details(details, res, model, budget)
    return _xrd_row(model, truth, res, dict(width_model=wm, dim=model.dim, seed=seed, budget=budget))


TANGENT = "Tangent (conventional)"


def fit_study3(eu, seed, method, budget, independent_streams=True, legacy_methods=False, details=None):
    data_seed, opt_seed = stream_seeds(seed, independent_streams)
    model, truth, _ = synth.absorption_edge(eu=eu, seed=data_seed)
    if method == TANGENT:
        eg_c = classic_tauc(model.E, model.y, m=0.5)
        eu_c = classic_urbach(model.E, model.y - model.y.min(), eg_c)
        return dict(eu_true=eu, seed=seed, method=TANGENT, eg_fit=eg_c, eu_fit=eu_c,
                    eg_true=truth[0], chi2=np.nan, evals=0, evals_used=0)
    res = run(method, model, budget, seed=opt_seed, legacy=legacy_methods)
    fit_details(details, res, model, budget)
    return dict(eu_true=eu, seed=seed, method=res.method, eg_fit=res.x[0], eu_fit=res.x[1],
                eg_true=truth[0], chi2=res.f, evals=res.evals, evals_used=res.evals,
                seconds=round(res.seconds, 2))


# the pilot wrappers reproduce the original runs: same stream for data and optimizer, and the
# original hybrid / CMA-ES restart behaviour (legacy_methods=True)
def task_study1(args):
    return fit_study1(*args, independent_streams=False, legacy_methods=True)


def task_study2(args):
    return fit_study2(*args, independent_streams=False, legacy_methods=True)


def task_study3(args):
    eu, seed, budget = args
    return [fit_study3(eu, seed, m, budget, independent_streams=False, legacy_methods=True)
            for m in [TANGENT] + EDGE_METHODS]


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


def fit_study4(scen, fit_type, seed, budget, method="CMA-ES+TRF", objective_type="neyman",
               independent_streams=True, legacy_methods=False, details=None):
    distort, fits = STUDY4[scen]
    data_seed, opt_seed = stream_seeds(seed, independent_streams)
    data = synth.distorted_pattern(seed=data_seed, **distort)
    model = synth.pattern_model(data, objective_type=objective_type, **fits[fit_type])
    truth = synth.pattern_truth(data, model)
    res = run(method, model, budget, seed=opt_seed, legacy=legacy_methods)
    fit_details(details, res, model, budget)
    chi2_red, pval = _gof(res.f, len(model.y), model.dim)
    row = dict(scenario=scen, fit_type=fit_type, method=method, seed=seed, dim=model.dim, chi2=res.f,
               chi2_red=chi2_red, chi2_pvalue=pval, chi2_true=model.objective(truth),
               evals=res.evals, evals_used=res.evals, seconds=round(res.seconds, 2))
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


def task_study4(args):
    return fit_study4(*args, independent_streams=False, legacy_methods=True)


# scenario -> (generator options, {fit_type: model options}); every scenario also gets the
# tangent with m = 1/2 (the usual assumption); E4 (true m = 2) also gets a tangent with m = 2
STUDY5 = {
    "E0 clean": ({}, {"joint_base": {}}),
    "E1 exciton": (dict(exciton=(0.25, -0.03, 0.04)),
                   {"joint_base": {}, "joint_extended": dict(fit_exciton=True)}),
    "E2 fringes": (dict(fringes=(0.03, 800)), {"joint_base": {}}),
    "E3 scatter": (dict(scatter=0.3), {"joint_base": {}, "joint_extended": dict(fit_scatter=True)}),
    "E4 indirect": (dict(m=2.0, eg=3.27), {"joint_m0.5": dict(fit_m=0.5), "joint_m2": dict(fit_m=2.0)}),
}


TANGENTS = {"tangent": 0.5, "tangent_m2": 2.0}  # fit_type -> assumed Tauc exponent


def study5_fit_types(scen):
    tangents = ["tangent", "tangent_m2"] if scen.startswith("E4") else ["tangent"]
    return tangents + list(STUDY5[scen][1])


def fit_study5(scen, seed, fit_type, budget, independent_streams=True, legacy_methods=False, details=None):
    """One fit of study 5: a tangent analysis or a joint MS-TRF fit (same noisy data per seed)."""
    gen, fits = STUDY5[scen]
    data_seed, opt_seed = stream_seeds(seed, independent_streams)
    model, truth, _ = synth.absorption_edge(seed=data_seed, **gen, **fits.get(fit_type, {}))
    eg_true, eu_true = truth[0], truth[1]

    def row(eg, eu, **kw):
        return dict(scenario=scen, seed=seed, fit_type=fit_type, eg_fit=eg, eg_true=eg_true,
                    eg_err_meV=(eg - eg_true) * 1000, eu_fit=eu, eu_true=eu_true,
                    eu_err_pct=(eu - eu_true) / eu_true * 100, **kw)

    if fit_type in TANGENTS:
        m = TANGENTS[fit_type]
        eg_c = classic_tauc(model.E, model.y, m=m)
        eu_c = classic_urbach(model.E, model.y - model.y.min(), eg_c)
        return row(eg_c, eu_c, fit_m=m, evals=0, evals_used=0)
    res = run("MS-TRF", model, budget, seed=opt_seed, legacy=legacy_methods)
    fit_details(details, res, model, budget)
    chi2_red, pval = _gof(res.f, len(model.y), model.dim)
    return row(res.x[0], res.x[1], fit_m=model.m, dim=model.dim, chi2=res.f, chi2_red=chi2_red,
               chi2_pvalue=pval, bic=model.bic(res.x), evals=res.evals, evals_used=res.evals,
               seconds=round(res.seconds, 2))


def mark_bic_selection(rows):
    """E4: flag, per seed, the joint fit (m = 1/2 or m = 2) with the lower BIC."""
    best = {}
    for r in rows:
        if r["scenario"].startswith("E4") and r["fit_type"].startswith("joint"):
            k = r["seed"]
            if k not in best or r["bic"] < best[k]["bic"]:
                best[k] = r
    for r in rows:
        if r["scenario"].startswith("E4") and r["fit_type"].startswith("joint"):
            r["bic_selected"] = r is best[r["seed"]]
    return rows


def task_study5(args):
    scen, seed, budget = args
    return mark_bic_selection([fit_study5(scen, seed, ft, budget, independent_streams=False, legacy_methods=True)
                               for ft in study5_fit_types(scen)])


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
    envinfo.record(OUT, " ".join(["pilot.py"] + sys.argv[1:]), N_PROCS)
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
