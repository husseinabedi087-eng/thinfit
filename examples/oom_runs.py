"""JAP revision step 7: out-of-model tests (Reviewer 2 point 2; Reviewer 3 point 3).

Data come from generators outside the fitting family (thinfit/oom.py); the fitted models are the
paper's (pseudo-Voigt WH whole pattern; free-width pair; joint Tauc-Urbach edge).

Parts, in run order:
  lab6      per seed: LaB6 pattern measured with the physical instrument; every reflection fitted
            with one pseudo-Voigt + Ka2 + linear background (deviance, MS-TRF 3000, +-0.6 deg), then
            a Caglioti U, V, W through the fitted widths, as a practitioner calibrates
  pair_thr  Monte Carlo misfit threshold for the Study 1 pair design (none existed): deviance/dof at
            the TRUE parameters of 2000 clean Study 1 datasets per separation, seeds 100000-101999
            (data child of SeedSequence(k), as calibrate_threshold.py --independent-streams)
  optics    film on glass, d = 200/500/1000 nm x 30 seeds; analyses (a) A = -log10 T and
            (b) alpha = ln[(1 - R)/T]/d; joint fit without and with the exciton term (MS-TRF 8000,
            per-point sigma from the T and R noise), tangents T1-T3
  pair      overlapping pair at 0.5/1/2 FWHM x 30 seeds per scenario and fit type, MS-TRF 15 000
  pattern   whole pattern, WH model, per scenario and fit type, MS-TRF and CMA-ES+TRF 30 000

Streams: data from SeedSequence([part code, scenario, condition, seed]).spawn(2)[0], the same for every
fit type and method of a dataset; optimizer from a separate sequence per fit type and method.
Records: <out>/<part>.jsonl.gz, one gzip member per task; a rerun skips finished tasks.

Usage:
  python examples/oom_runs.py [--out results/revision/oom] [--only lab6,...] [--seeds 30] [--scale 1.0]
--scale multiplies every evaluation budget (quick tests only).
"""
import argparse
import datetime
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import pilot  # noqa: E402  (one BLAS thread per worker; must come before numpy)
import numpy as np  # noqa: E402
from multiprocessing import Pool  # noqa: E402

import envinfo  # noqa: E402
import details_io  # noqa: E402
import full_study as fs  # noqa: E402
import uncertainty_tools as U  # noqa: E402
from thinfit import synth, run, oom  # noqa: E402
from thinfit.xrd import XRDModel  # noqa: E402
from thinfit.absorption import (AbsorptionEdgeModel, classic_tauc, classic_urbach, tauc_fixed_range,  # noqa: E402
                                tauc_segmented)
from thinfit.scherrer import window_model  # noqa: E402
from thinfit.semireal import fit_caglioti  # noqa: E402

OBJ = "deviance"
SEPS = (0.5, 1.0, 2.0)
THICK = (200.0, 500.0, 1000.0)
SCEN = list(oom.SCENARIOS)
PATTERN_FITS = {"V voigt": ["naive"], "P pearson7": ["naive"], "I instrument": ["naive", "remedy"],
                "B background": ["naive", "remedy"], "A all": ["naive", "remedy"]}
PAIR_FITS = {"V voigt": ["naive"], "P pearson7": ["naive"], "I instrument": ["naive", "remedy"],
             "B background": ["naive"], "A all": ["naive", "remedy"]}
FIT_TYPES = ["naive", "remedy"]
METHODS = ["MS-TRF", "CMA-ES+TRF"]
CODE = dict(lab6=72, optics=73, pair_data=74, pair_opt=75, pattern_data=76, pattern_opt=77)
ORDER = ["lab6", "pair_thr", "optics", "pair", "pattern"]
KEYS = dict(lab6=("seed",), pair_thr=("sep", "chunk"), optics=("d_nm", "seed"),
            pair=("scenario", "fit_type", "sep", "seed"), pattern=("scenario", "fit_type", "method", "seed"))
COST = dict(lab6=5.0, pair_thr=2.0, optics=3.0, pair=3.3, pattern=73.0)   # CPU s per task, ETA only
THR_N, THR_CHUNK, THR_SEED0 = 2000, 100, 100000
INSTRUMENT = oom.Instrument()
LAB6_HALF, LAB6_WIN, LAB6_BUDGET = 0.6, 0.15, 3000
B_PAIR, B_PATTERN, B_EDGE = 15000, 30000, 8000


def _rng(*key):
    return np.random.default_rng(U.task_seeds(*key)[0])


def _b(n, scale):
    return max(int(round(n * scale)), 50)


# ------------------------------------------------------------------ tasks
def t_lab6(seed, scale):
    x, y, pos = oom.lab6_pattern(INSTRUMENT, _rng(CODE["lab6"], seed))
    fits = []
    for p in pos:
        m = window_model(x, y, [(p - LAB6_WIN, p + LAB6_WIN)], p, half_window=LAB6_HALF, objective_type=OBJ)
        r = run("MS-TRF", m, _b(LAB6_BUDGET, scale), seed=0)
        x0, h, w, eta = m.peak_params(r.x)[0]
        fits.append(dict(card=p, x0=x0, height=h, fwhm=w, eta=eta, dev_red=m.reduced_chi2(r.x)))
    uvw = fit_caglioti([f["x0"] for f in fits], [f["fwhm"] for f in fits])
    return dict(seed=seed, uvw=list(uvw), peaks=fits, slit_deg=INSTRUMENT.slit_deg,
                fcj=[INSTRUMENT.s_half / INSTRUMENT.radius, INSTRUMENT.h_half / INSTRUMENT.radius])


def t_pair_thr(sep, chunk):
    from thinfit import stream_seeds
    vals = []
    for k in range(THR_SEED0 + chunk * THR_CHUNK, THR_SEED0 + (chunk + 1) * THR_CHUNK):
        model, truth, _ = synth.overlap_pair(separation_fwhm=sep, seed=stream_seeds(k)[0], objective_type=OBJ)
        vals.append(model.objective(truth) / (len(model.y) - model.dim))
    return dict(sep=sep, chunk=chunk, values=vals, n_points=len(model.y), dim=model.dim)


def _edge_fit(E, y, s, exciton, opt_seed, budget):
    model = AbsorptionEdgeModel(E, y, m=0.5, sigma=s, exciton=exciton)
    res = run("MS-TRF", model, budget, seed=opt_seed)
    lo, hi = model.lower, model.upper
    at = bool(np.any((res.x[:2] <= lo[:2] + 1e-9 * (hi[:2] - lo[:2])) | (res.x[:2] >= hi[:2] - 1e-9 * (hi[:2] - lo[:2]))))
    return dict(eg=float(res.x[0]), eu=float(res.x[1]), chi2=float(res.f), n=len(y), dim=model.dim,
                chi2_red=float(model.reduced_chi2(res.x)), bic=float(model.bic(res.x)), at_bound=at,
                x=[float(v) for v in res.x], evals=int(res.evals))


def t_optics(d_nm, seed, scale):
    ss = U.task_seeds(CODE["optics"], int(d_nm), seed)
    spec = oom.optical_spectrum(d_nm, np.random.default_rng(ss[0]))
    cur = oom.practitioner_curves(spec)
    opt = ss[1].spawn(4)
    out = dict(d_nm=d_nm, seed=seed, n_kept=cur["n_kept"], n_total=cur["n_total"],
               eg_true=spec["truth"]["eg"], eu_true=spec["truth"]["eu"],
               T_min=float(spec["T_meas"].min()), E_min_kept=float(cur["E"].min()), E_max_kept=float(cur["E"].max()))
    j = 0
    for name, y, s in (("A", cur["A"], cur["sA"]), ("alpha", cur["alpha"], cur["salpha"])):
        E = cur["E"]
        for ft, exc in (("joint_base", False), ("joint_exciton", True)):
            out[f"{name}:{ft}"] = _edge_fit(E, y, s, exc, opt[j], _b(B_EDGE, scale))
            j += 1
        tang = {}
        eg = classic_tauc(E, y, m=0.5)
        tang["T1"] = eg
        tang["T2"], _ = tauc_fixed_range(E, y, m=0.5)
        tang["T3"], _ = tauc_segmented(E, y, m=0.5)
        for t, eg in tang.items():
            eu = classic_urbach(E, y - y.min(), eg) if np.isfinite(eg) else np.nan
            out[f"{name}:{t}"] = dict(eg=float(eg), eu=float(eu))
    return out


def _calib(lab6, seed):
    return tuple(lab6[seed]["uvw"])


def t_pair(scenario, fit_type, sep, seed, uvw, scale):
    si = SCEN.index(scenario)
    data = oom.oom_pair(scenario, sep, _rng(CODE["pair_data"], si, SEPS.index(sep), seed), instrument=INSTRUMENT)
    inst = uvw if fit_type == "remedy" else None
    model = XRDModel(data["x"], data["y"], data["windows"], phases=[0, 1], width_model="free", bg_order=2,
                     labels=data["labels"], objective_type=OBJ, instrument=inst)
    opt = U.task_seeds(CODE["pair_opt"], si, FIT_TYPES.index(fit_type), SEPS.index(sep), seed)[1]
    res = run("MS-TRF", model, _b(B_PAIR, scale), seed=opt)
    pk = model.peak_params(res.x)
    o = np.argsort(pk[:, 0])                              # PbS(400) = low-angle peak
    pk = pk[o]
    w_true = data["true_fwhm_sample"]
    rel = pk[:, 2] / w_true - 1
    pos_err = np.abs(pk[:, 0] - data["true_pos"])
    lo, hi = model.fwhm_bounds
    return dict(scenario=scenario, fit_type=fit_type, sep=sep, seed=seed, dev=float(res.f),
                dev_red=float(model.reduced_chi2(res.x)), n=len(model.y), dim=model.dim,
                fwhm_fit=pk[:, 2], fwhm_true=w_true, ib_true=data["true_ib_sample"], fwhm_rel_err=rel,
                pos_err=pos_err, eta=pk[:, 3], swapped=bool(o[0] != 0),
                fwhm_at_bound=bool(np.any((pk[:, 2] <= lo * (1 + 1e-6)) | (pk[:, 2] >= hi * (1 - 1e-6)))),
                recovered=bool(np.all(np.abs(rel) < 0.05) and np.all(pos_err < 0.02)), m7=data["m7"],
                uvw=list(inst) if inst else None, x=res.x, evals=int(res.evals))


def t_pattern(scenario, fit_type, method, seed, uvw, scale):
    si = SCEN.index(scenario)
    data = oom.oom_pattern(scenario, _rng(CODE["pattern_data"], si, seed), instrument=INSTRUMENT)
    opts = {}
    if fit_type == "remedy":
        if oom.SCENARIOS[scenario][2]:
            opts["bg_order"] = 6
        if oom.SCENARIOS[scenario][1]:
            opts["instrument"] = uvw
    model = synth.pattern_model(data, objective_type=OBJ, **opts)
    opt = U.task_seeds(CODE["pattern_opt"], si, FIT_TYPES.index(fit_type), METHODS.index(method), seed)[1]
    res = run(method, model, _b(B_PATTERN, scale), seed=opt)
    ph = model.phase_params(res.x)
    rec = dict(scenario=scenario, fit_type=fit_type, method=method, seed=seed, dev=float(res.f),
               dev_red=float(model.reduced_chi2(res.x)), n=len(model.y), dim=model.dim,
               opts={k: (list(v) if isinstance(v, tuple) else v) for k, v in opts.items()}, m7=data["m7"],
               x=res.x, evals=int(res.evals))
    for k, name in enumerate(("ZnO", "PbS")):
        d_t, e_t = data["size_nm"][k], data["strain"][k]
        rec.update({f"{name}_D": float(ph[k, 0]), f"{name}_D_true": d_t, f"{name}_D_rel_err": float(ph[k, 0] / d_t - 1),
                    f"{name}_eps": float(ph[k, 1]), f"{name}_eps_true": e_t,
                    f"{name}_eps_rel_err": float(ph[k, 1] / e_t - 1), f"{name}_eta": float(ph[k, 2])})
    widths = model.peak_params(res.x)[:, 2]
    for lab in ("PbS(400)", "ZnO(103)"):
        i = data["labels"].index(lab)
        rec[f"{lab}_fwhm_fit"] = float(widths[i])
        rec[f"{lab}_fwhm_true"] = float(data["true_fwhm_sample"][i])
        rec[f"{lab}_ib_true"] = float(data["true_ib_sample"][i])
        rec[f"{lab}_fwhm_wh"] = float(data["true_fwhm_wh"][i])
        rec[f"{lab}_fwhm_rel_err"] = float(widths[i] / data["true_fwhm_sample"][i] - 1)
    return rec


FUNCS = dict(lab6=t_lab6, pair_thr=t_pair_thr, optics=t_optics, pair=t_pair, pattern=t_pattern)


def run_task(job):
    i, part, args = job
    t0 = time.perf_counter()
    rec = FUNCS[part](*args)
    return i, rec, time.perf_counter() - t0


def build_tasks(part, a, recs):
    seeds = range(a.seeds)
    sc = a.scale
    if part == "lab6":
        return [((k,), (k, sc)) for k in seeds]
    if part == "pair_thr":
        n = max(a.thr_n // THR_CHUNK, 1)
        return [((s, c), (s, c)) for s in SEPS for c in range(n)]
    if part == "optics":
        return [((d, k), (d, k, sc)) for d in THICK for k in seeds]
    lab6 = {r["seed"]: r for r in recs["lab6"]}
    if part == "pair":
        return [((s, ft, sep, k), (s, ft, sep, k, _calib(lab6, k), sc))
                for k in seeds for s, fts in PAIR_FITS.items() for ft in fts for sep in SEPS if k in lab6]
    if part == "pattern":
        return [((s, ft, m, k), (s, ft, m, k, _calib(lab6, k), sc))
                for k in seeds for s, fts in PATTERN_FITS.items() for ft in fts for m in METHODS if k in lab6]
    raise ValueError(part)


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    return o


def _k(values):
    return tuple(str(v) for v in values)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "revision", "oom"))
    ap.add_argument("--only", default="")
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--thr-n", type=int, default=THR_N)
    ap.add_argument("--scale", type=float, default=1.0, help="budget factor, quick tests only")
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    if os.path.normcase(out).startswith(os.path.normcase(os.path.join(ROOT, "results", "full"))):
        sys.exit("ERROR: must not write into results/full/")
    os.makedirs(out, exist_ok=True)
    log = open(os.path.join(out, "oom_runs.log"), "a", encoding="utf-8", newline="\n")
    sys.stdout = fs.Tee(sys.__stdout__, log)
    sys.stderr = fs.Tee(sys.__stderr__, log)
    run_id = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    print("=" * 78)
    print(envinfo.record(out, "oom_runs.py " + " ".join(sys.argv[1:]), pilot.N_PROCS))
    print(f"run {run_id}: seeds {a.seeds}, threshold datasets {a.thr_n}, scale {a.scale}; independent streams")
    print("=" * 78, flush=True)
    parts = [p for p in ORDER if not a.only or p in a.only.split(",")]
    paths = {p: os.path.join(out, f"{p}.jsonl.gz") for p in ORDER}
    recs = {}
    for p in ORDER:
        details_io.repair_details(paths[p])
        recs[p] = details_io.load_details(paths[p])[0]
    t_start = time.perf_counter()
    with Pool(pilot.N_PROCS) as pool:
        for p in parts:
            tasks = build_tasks(p, a, recs)
            done = {_k(tuple(r[k] for k in KEYS[p])) for r in recs[p]}
            todo = [t for t in tasks if _k(t[0]) not in done]
            cost = COST[p] * max(a.scale, 0.02)
            print(f"--- {p}: {len(tasks) - len(todo)} done, {len(todo)} to do; estimate "
                  f"{fs.hms(len(todo) * cost / pilot.N_PROCS)}; started {datetime.datetime.now():%Y-%m-%d %H:%M}",
                  flush=True)
            if not todo:
                continue
            jobs = [(i, p, t[1]) for i, t in enumerate(todo)]
            t0 = time.perf_counter()
            for j, (i, rec, sec) in enumerate(pool.imap_unordered(run_task, jobs, chunksize=1), 1):
                rec.update(run_id=run_id, seconds=round(sec, 2),
                           finished=datetime.datetime.now().isoformat(timespec="seconds"))
                rec = _clean(rec)
                details_io.append_record(paths[p], rec)
                recs[p].append(rec)
                el = time.perf_counter() - t0
                if j == len(jobs) or j % max(len(jobs) // 40, 1) == 0 or len(jobs) <= 40:
                    print(f"[{datetime.datetime.now():%H:%M:%S}] {p:9s} {j:>5}/{len(jobs):<5} "
                          f"{' | '.join(str(v) for v in todo[i][0]):40s} {sec:6.1f} s | part elapsed {fs.hms(el)} | "
                          f"part ETA {fs.hms(el / j * (len(jobs) - j))}", flush=True)
            print(f"--- {p} complete at {datetime.datetime.now():%Y-%m-%d %H:%M}", flush=True)
    print(f"ALL DONE in {fs.hms(time.perf_counter() - t_start)}", flush=True)


if __name__ == "__main__":
    main()
