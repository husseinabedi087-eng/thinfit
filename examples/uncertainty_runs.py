"""JAP revision step 6: identifiability and uncertainty (Reviewer 2 point 4; Reviewer 3 minor 2).

Parts, in run order (each depends only on the parts before it):
  s1_base     Study 1 pair, 3 separations x 30 seeds: best-known fit (the study's fits of every
              method and the HP test fits, each polished by TRF), Poisson Fisher covariance, and
              100 independent TRF starts (max 3000 evaluations each) for the distinct-solution count
  s2_base     Study 2 WH model (30 seeds): best-known fit from the 30k/60k study and HP fits,
              polished; Poisson Fisher covariance of D, eps, eta of both phases
  s3_base     Study 3 edge, 3 Eu x 30 seeds: best-known fit (polished study fits); Gaussian Fisher
  s1_profile  profile likelihood of the PbS(400) and ZnO(103) FWHM: 25-point grid, the other 10
              parameters re-optimized by TRF (warm start from the neighbour + random starts,
              4000 evaluations per grid point); peaks identified by 2-theta order
  s8_icc      Study 8 effective sample size: 20 new draws of the two RRUFF patterns (Poisson
              resampling of the raw counts) x 10 thinning replicates x 3 separations x 2 models,
              MS-TRF 15 000
  s2_boot     parametric bootstrap B = 50 on 5 seeds (fixed quantile rule), MS-TRF 30 000
  s3_boot     parametric (Gaussian, known sigma) bootstrap B = 200, MS-TRF 5000
  s1_boot     parametric (Poisson) bootstrap B = 200, MS-TRF 15 000

Every task draws from its own streams, SeedSequence([part code, condition, seed, replicate]).spawn(2)
(child 0 = data, child 1 = optimizer), so results do not depend on the order or on resumes.
Records: <out>/<part>.jsonl.gz, one gzip member per task (crash-safe; see details_io). A rerun
skips every task already on file.

Usage:
  python examples/uncertainty_runs.py [--out results/revision/uncertainty] [--only s1_base,...]
         [--seeds 30] [--boot 200] [--boot2 50] [--scale 1.0] [--icc-patterns 20] [--icc-reps 10]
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
import extra_studies as ex  # noqa: E402
import uncertainty_tools as U  # noqa: E402
from thinfit import synth, run, stream_seeds  # noqa: E402
from thinfit.xrd import XRDModel  # noqa: E402
from thinfit.absorption import AbsorptionEdgeModel  # noqa: E402

OBJ = "deviance"
SEPS = (0.5, 1.0, 2.0)
EUS = tuple(fs.URBACH)
PEAKS = ("PbS(400)", "ZnO(103)")       # class 0 = low-angle peak, class 1 = high-angle peak
S8_MODELS = tuple(ex.STUDY8_MODELS)
CODE = dict(s1_profile=61, s1_boot=62, s1_ms=63, s2_boot=64, s3_boot=65, s8_pattern=66, s8_fit=67)
ORDER = ["s1_base", "s2_base", "s3_base", "s1_profile", "s8_icc", "s2_boot", "s3_boot", "s1_boot"]
KEYS = dict(s1_base=("sep", "seed"), s2_base=("seed",), s3_base=("eu", "seed"),
            s1_profile=("sep", "seed", "peak"), s8_icc=("sep", "model", "pattern", "rep"),
            s2_boot=("seed", "b"), s3_boot=("eu", "seed", "b"), s1_boot=("sep", "seed", "b"))
# per-task CPU seconds at scale 1 (6 busy workers on an i7-10750H), only for the ETA
COST = dict(s1_base=14.0, s2_base=25.0, s3_base=1.5, s1_profile=30.0, s8_icc=3.3, s2_boot=83.0,
            s3_boot=0.7, s1_boot=3.9)
S2_QUANTILES = (0.5, 0.1, 0.3, 0.7, 0.9)  # s2_boot seeds: median-error seed, then these error ranks


def _b(n, scale):
    return max(int(round(n * scale)), 60)


def _lst(a):
    return np.asarray(a, float).tolist()


# ------------------------------------------------------------------ data
def s1_data(sep, seed):
    data_seed, _ = stream_seeds(seed)
    return synth.overlap_pair(separation_fwhm=sep, seed=data_seed, objective_type=OBJ)


def s2_data(seed):
    data_seed, _ = stream_seeds(seed)
    return synth.full_pattern(width_model="wh", seed=data_seed, objective_type=OBJ)


def s3_data(eu, seed):
    data_seed, _ = stream_seeds(seed)
    return synth.absorption_edge(eu=eu, seed=data_seed)


def xrd_like(model, y):
    return XRDModel(model.x, y, model.windows, phases=model.phases, width_model=model.width_model,
                    bg_order=model.bg_order, labels=model.labels, objective_type=model.objective_type)


def best_of(model, candidates, max_nfev):
    """Polish every candidate vector by one TRF run; the lowest objective wins."""
    best = (np.inf, None, -1)
    for i, x in enumerate(candidates):
        f, xb = U.polish(model, np.clip(x, model.lower, model.upper), max_nfev)
        if f < best[0]:
            best = (f, xb, i)
    return best


# ------------------------------------------------------------------ tasks
def t_s1_base(sep, seed, candidates, scale, n_starts):
    model, truth, _ = s1_data(sep, seed)
    f, x, src = best_of(model, candidates, _b(3000, scale))
    cov, fixed, cond, ok = U.fisher_poisson(model, x)
    _, opt = U.task_seeds(CODE["s1_ms"], SEPS.index(sep), seed)
    ends = []
    rng = np.random.default_rng(opt)
    for _ in range(n_starts):
        ends += U.trf_runs(model, [model.lower + rng.random(model.dim) * (model.upper - model.lower)],
                           _b(3000, scale))
    pk, bg, swapped = U.sort_pair(model, x)
    pk_t, bg_t, _ = U.sort_pair(model, truth)
    ms_pk = [U.sort_pair(model, xe)[0] for _, xe in ends]
    return dict(sep=sep, seed=seed, best_f=f, x=_lst(x), source=src, n_candidates=len(candidates),
                truth=_lst(truth), peaks=_lst(pk), bg=_lst(bg), swapped=swapped, peaks_true=_lst(pk_t),
                bg_true=_lst(bg_t), fisher_cov=_lst(cov), at_bound=fixed.tolist(), fisher_cond=cond,
                fisher_ok=ok, f_true=model.objective(truth), n_points=len(model.y), dim=model.dim,
                ms_f=[e[0] for e in ends], ms_peaks=[_lst(p) for p in ms_pk], ms_x=[_lst(e[1]) for e in ends])


def t_s1_profile(sep, seed, peak, x_best, scale, n_grid, per_point, ms_x=()):
    """Profile of the FWHM of the peak of 2-theta class c (0 = PbS(400), low angle).

    At every grid width w the other parameters are re-optimized with the order-preserving reduced
    model (OrderedReducedModel), with the fixed width in either slot. Pass 1 walks outward from the
    best fit: TRF from the neighbour's solution and from the best fit (and up to 5 of the base
    multi-start minima), then random starts in both slots. Pass 2 re-starts TRF at every point from
    both neighbours' solutions; the lower value is kept."""
    model, truth, _ = s1_data(sep, seed)
    c = PEAKS.index(peak)
    x_best = np.asarray(x_best, float)
    pk = model.peak_params(x_best)
    w_star = pk[np.argsort(pk[:, 0], kind="stable")[c], 2]
    lo_b, hi_b = model.fwhm_bounds
    grid = U.profile_grid(w_star, lo_b, hi_b, n=n_grid)
    _, opt = U.task_seeds(CODE["s1_profile"], SEPS.index(sep), seed, c)
    rng = np.random.default_rng(opt)
    budget = _b(per_point, scale)
    warm_budget = max(budget // 8, 60)

    def solve(w, starts, n_random_budget):
        best = (np.inf, None)
        for s in range(model.n_peaks):
            red = U.OrderedReducedModel(model, s, w, c)
            for xs in starts:
                for f, xr in U.trf_runs(red, [red.reduce(xs)], warm_budget):
                    if f < best[0]:
                        best = (f, red.expand(xr))
            if n_random_budget:
                for f, xr in U.trf_runs(red, [], n_random_budget // 2, rng=rng):
                    if f < best[0]:
                        best = (f, red.expand(xr))
        return best

    res = [(np.inf, None)] * len(grid)
    mid = int(np.argmin(np.abs(np.log(grid / w_star))))
    extra = [np.asarray(v, float) for v in ms_x][:5]
    for idx in list(range(mid, len(grid))) + list(range(mid - 1, -1, -1)):
        nb = idx - 1 if idx > mid else idx + 1
        starts = [x_best] + extra + ([res[nb][1]] if idx != mid and res[nb][1] is not None else [])
        n_warm = len(starts) * 2 * warm_budget
        res[idx] = solve(grid[idx], starts, max(budget - n_warm, 0))
    for idx in range(len(grid)):  # pass 2
        starts = [res[j][1] for j in (idx - 1, idx + 1) if 0 <= j < len(grid) and res[j][1] is not None]
        cand = solve(grid[idx], starts, 0)
        if cand[0] < res[idx][0]:
            res[idx] = cand
    dev = [r[0] for r in res]
    cols = dict(other_fwhm=[], eta=[], other_eta=[], pos=[], other_pos=[], height=[], other_height=[])
    for f, xf in res:
        p = model.peak_params(xf) if xf is not None else np.full((2, 4), np.nan)
        o = np.argsort(p[:, 0], kind="stable") if xf is not None else [c, 1 - c]
        cols["other_fwhm"].append(p[o[1 - c], 2]); cols["eta"].append(p[o[c], 3]); cols["other_eta"].append(p[o[1 - c], 3])
        cols["pos"].append(p[o[c], 0]); cols["other_pos"].append(p[o[1 - c], 0])
        cols["height"].append(p[o[c], 1]); cols["other_height"].append(p[o[1 - c], 1])
    return dict(sep=sep, seed=seed, peak=peak, w_best=float(w_star), f_best=float(model.objective(x_best)),
                grid=_lst(grid), dev=_lst(dev), budget_per_point=budget, fwhm_true=0.20,
                **{k: _lst(v) for k, v in cols.items()})


def t_s1_boot(sep, seed, b, x_best, scale):
    model, truth, _ = s1_data(sep, seed)
    data, opt = U.task_seeds(CODE["s1_boot"], SEPS.index(sep), seed, b)
    mu = np.clip(model.simulate(np.asarray(x_best, float)), 0, None)
    y = np.random.default_rng(data).poisson(mu).astype(float)
    m = xrd_like(model, y)
    r = run("MS-TRF", m, _b(15000, scale), seed=opt)
    pk, bg, swapped = U.sort_pair(m, r.x)
    return dict(sep=sep, seed=seed, b=b, f=r.f, peaks=_lst(pk), bg=_lst(bg), swapped=swapped, evals=r.evals)


def t_s2_base(seed, candidates, scale):
    model, truth, _ = s2_data(seed)
    f, x, src = best_of(model, candidates, _b(3000, scale))
    cov, fixed, cond, ok = U.fisher_poisson(model, x)
    a = model.per_peak * model.n_peaks
    idx = list(range(a, a + 6))  # D, eps, eta of ZnO, then PbS
    return dict(seed=seed, best_f=f, x=_lst(x), source=src, n_candidates=len(candidates),
                phase=_lst(model.phase_params(x)), phase_true=_lst(model.phase_params(truth)),
                cov_phase=_lst(cov[np.ix_(idx, idx)]), at_bound=fixed.tolist(), fisher_cond=cond,
                fisher_ok=ok, f_true=model.objective(truth), n_points=len(model.y), dim=model.dim)


def t_s2_boot(seed, b, x_best, scale):
    model, truth, _ = s2_data(seed)
    data, opt = U.task_seeds(CODE["s2_boot"], 0, seed, b)
    mu = np.clip(model.simulate(np.asarray(x_best, float)), 0, None)
    m = xrd_like(model, np.random.default_rng(data).poisson(mu).astype(float))
    r = run("MS-TRF", m, _b(30000, scale), seed=opt)
    return dict(seed=seed, b=b, f=r.f, phase=_lst(m.phase_params(r.x)), evals=r.evals)


def t_s3_base(eu, seed, candidates, scale):
    model, truth, _ = s3_data(eu, seed)
    f, x, src = best_of(model, candidates, _b(3000, scale))
    cov, fixed, cond, ok = U.fisher_gaussian(model, x)
    return dict(eu=eu, seed=seed, best_f=f, x=_lst(x), source=src, n_candidates=len(candidates),
                truth=_lst(truth), cov=_lst(cov), at_bound=fixed.tolist(), fisher_cond=cond, fisher_ok=ok,
                sigma=float(model.sigma), n_points=len(model.y), dim=model.dim)


def t_s3_boot(eu, seed, b, x_best, scale):
    model, truth, _ = s3_data(eu, seed)
    data, opt = U.task_seeds(CODE["s3_boot"], EUS.index(eu), seed, b)
    y = model.simulate(np.asarray(x_best, float)) + np.random.default_rng(data).normal(0, model.sigma, len(model.y))
    m = AbsorptionEdgeModel(model.E, y, m=model.m, sigma=model.sigma)
    r = run("MS-TRF", m, _b(5000, scale), seed=opt)
    return dict(eu=eu, seed=seed, b=b, f=r.f, x=_lst(r.x), evals=r.evals)


def s8_raw(pattern):
    """A new measurement of both reference patterns: Poisson counts with the RRUFF counts as means."""
    ref = ex.study8_reference()
    data, _ = U.task_seeds(CODE["s8_pattern"], pattern)
    rng = np.random.default_rng(data)
    return (rng.poisson(ref["galena"]["y_raw"]).astype(float), rng.poisson(ref["zincite"]["y_raw"]).astype(float))


def t_s8_icc(sep, model_type, pattern, rep, scale):
    seeds = U.task_seeds(CODE["s8_fit"], pattern, rep)
    row = ex.fit_study8(sep, rep, model_type, "MS-TRF", budget=_b(ex.STUDY8_BUDGET, scale),
                        raw=s8_raw(pattern), seeds=seeds)
    row.update(sep=sep, model=model_type, pattern=pattern)
    return row


FUNCS = dict(s1_base=t_s1_base, s2_base=t_s2_base, s3_base=t_s3_base, s1_profile=t_s1_profile,
             s8_icc=t_s8_icc, s2_boot=t_s2_boot, s3_boot=t_s3_boot, s1_boot=t_s1_boot)


def run_task(job):
    i, part, args = job
    t0 = time.perf_counter()
    rec = FUNCS[part](*args)
    return i, rec, time.perf_counter() - t0


# ------------------------------------------------------------------ candidates from earlier runs
def _details(name):
    recs, _ = details_io.load_details(os.path.join(ROOT, "results", "revision", name))
    return [r for r in recs if "x" in r]


def candidates_s1():
    out = {}
    for r in _details("study1_details.jsonl.gz"):
        out.setdefault((float(r["separation_fwhm"]), int(r["seed"])), []).append(r["x"])
    for r in _details(os.path.join("hp", "test_details.jsonl.gz")):
        if r["dataset"].startswith("s1_"):
            out.setdefault((float(r["dataset"].split("_")[1]), int(r["seed"])), []).append(r["x"])
    return out


def candidates_s2():
    out = {}
    for r in _details("study2_30k_details.jsonl.gz") + _details("study2_60k_details.jsonl.gz"):
        if r["width_model"] == "wh":
            out.setdefault(int(r["seed"]), []).append(r["x"])
    for r in _details(os.path.join("hp", "test_details.jsonl.gz")):
        if r["dataset"].startswith("s2_wh"):
            out.setdefault(int(r["seed"]), []).append(r["x"])
    return out


def candidates_s3():
    out = {}
    for r in _details("study3_details.jsonl.gz"):
        out.setdefault((float(r["eu_true"]), int(r["seed"])), []).append(r["x"])
    return out


def ms_minima(rec, delta=50.0):
    """Up to 5 physically distinct multi-start minima within `delta` of the best (warm starts)."""
    F = np.asarray(rec["ms_f"], float)
    if F.size == 0:
        return []
    W = np.asarray(rec["ms_peaks"], float)[:, :, 2]
    reps = U.cluster_widths(F, W, delta, f_best=rec["best_f"])
    out = []
    for f, w, _ in reps[:5]:
        i = int(np.flatnonzero((np.abs(F - f) < 1e-9) & np.all(np.isclose(W, w), axis=1))[0])
        out.append(rec["ms_x"][i])
    return out


def s2_error(rec):
    ph, tr = np.asarray(rec["phase"]), np.asarray(rec["phase_true"])
    return float(np.max(np.abs(ph[:, :2] - tr[:, :2]) / tr[:, :2]))


# ------------------------------------------------------------------ task lists
def build_tasks(part, a, done_recs):
    seeds = range(a.seeds)
    sc = a.scale
    if part == "s1_base":
        cand = candidates_s1()
        return [((s, k), (s, k, cand.get((s, k), []), sc, a.ms_starts)) for s in SEPS for k in seeds]
    if part == "s2_base":
        cand = candidates_s2()
        return [((k,), (k, cand.get(k, []), sc)) for k in seeds]
    if part == "s3_base":
        cand = candidates_s3()
        return [((e, k), (e, k, cand.get((e, k), []), sc)) for e in EUS for k in seeds]
    if part == "s1_profile":
        base = {(r["sep"], r["seed"]): r for r in done_recs["s1_base"]}
        return [((s, k, p), (s, k, p, base[(s, k)]["x"], sc, a.grid, a.per_point, ms_minima(base[(s, k)])))
                for s in SEPS for k in seeds for p in PEAKS if (s, k) in base]
    if part == "s8_icc":
        return [((s, m, q, r), (s, m, q, r, sc)) for s in SEPS for m in S8_MODELS
                for q in range(a.icc_patterns) for r in range(a.icc_reps)]
    if part == "s2_boot":
        base = {r["seed"]: r for r in done_recs["s2_base"]}
        chosen = U.seeds_by_quantile({k: s2_error(r) for k, r in base.items()},
                                     S2_QUANTILES[:a.boot2_seeds])
        return [((k, b), (k, b, base[k]["x"], sc)) for k in chosen for b in range(a.boot2)]
    if part == "s3_boot":
        base = {(r["eu"], r["seed"]): r for r in done_recs["s3_base"]}
        return [((e, k, b), (e, k, b, base[(e, k)]["x"], sc)) for e in EUS for k in seeds for b in range(a.boot)
                if (e, k) in base]
    if part == "s1_boot":
        base = {(r["sep"], r["seed"]): r for r in done_recs["s1_base"]}
        return [((s, k, b), (s, k, b, base[(s, k)]["x"], sc)) for s in SEPS for k in seeds for b in range(a.boot)
                if (s, k) in base]
    raise ValueError(part)


def _clean(o):
    """JSON-safe copy: NumPy scalars and arrays become Python numbers and lists."""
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
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "revision", "uncertainty"))
    ap.add_argument("--only", default="")
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--boot", type=int, default=200)
    ap.add_argument("--boot2", type=int, default=50)
    ap.add_argument("--boot2-seeds", type=int, default=5)
    ap.add_argument("--grid", type=int, default=25)
    ap.add_argument("--per-point", type=int, default=4000)
    ap.add_argument("--ms-starts", type=int, default=100)
    ap.add_argument("--icc-patterns", type=int, default=20)
    ap.add_argument("--icc-reps", type=int, default=10)
    ap.add_argument("--scale", type=float, default=1.0, help="budget factor, quick tests only")
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    if os.path.normcase(out).startswith(os.path.normcase(os.path.join(ROOT, "results", "full"))):
        sys.exit("ERROR: must not write into results/full/")
    os.makedirs(out, exist_ok=True)
    log = open(os.path.join(out, "uncertainty_runs.log"), "a", encoding="utf-8")
    sys.stdout = fs.Tee(sys.__stdout__, log)
    sys.stderr = fs.Tee(sys.__stderr__, log)
    run_id = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    print("=" * 78)
    print(envinfo.record(out, "uncertainty_runs.py " + " ".join(sys.argv[1:]), pilot.N_PROCS))
    print(f"run {run_id}: seeds {a.seeds}, B {a.boot} (s1, s3), B {a.boot2} on {a.boot2_seeds} seeds (s2), "
          f"grid {a.grid} x {a.per_point} evals, {a.ms_starts} starts, ICC {a.icc_patterns} x {a.icc_reps}, "
          f"scale {a.scale}; independent streams")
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
                rec.update(run_id=run_id, seconds=round(sec, 2), finished=datetime.datetime.now().isoformat(timespec="seconds"))
                rec = _clean(rec)
                details_io.append_record(paths[p], rec)
                recs[p].append(rec)
                el = time.perf_counter() - t0
                if j == len(jobs) or j % max(len(jobs) // 40, 1) == 0 or len(jobs) <= 40:
                    print(f"[{datetime.datetime.now():%H:%M:%S}] {p:10s} {j:>5}/{len(jobs):<5} "
                          f"{' | '.join(str(v) for v in todo[i][0]):28s} {sec:6.1f} s | part elapsed {fs.hms(el)} | "
                          f"part ETA {fs.hms(el / j * (len(jobs) - j))}", flush=True)
            print(f"--- {p} complete at {datetime.datetime.now():%Y-%m-%d %H:%M}", flush=True)
    print(f"ALL DONE in {fs.hms(time.perf_counter() - t_start)}", flush=True)


if __name__ == "__main__":
    main()
