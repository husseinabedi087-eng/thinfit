"""JAP revision, step 5: hyperparameter sensitivity of the metaheuristics (Reviewer 2 point 3,
Reviewer 3 point 2). Crash-safe and resumable; writes only to <out> (default results/revision/hp).

Configurations (CONFIGS below; the defaults of the paper are one of each grid):
  DE/rand/1/bin  pop {20, 50, 100} x F {0.5, 0.8} x CR {0.1, 0.9}            12  (Storn & Price 1997)
  L-SHADE        published defaults (Tanabe & Fukunaga 2014)                  1
  PSO            swarm {20, 40, 100} x inertia {constant 0.7298, c = 1.49618   12
                 (Clerc & Kennedy 2002); linear 0.9 -> 0.4, c = 2.0 (Shi & Eberhart 1998,
                 1999)} x velocity clamp {0.2, none}
  GWO            pack {10, 30, 50}, a: 2 -> 0 over the whole budget             3  (Mirjalili et al. 2014)
  CMA-ES (IPOP)  sigma0 {0.1, 0.3, 0.5} x popsize {1, 2, 4} x default            9  (Auger & Hansen 2005)
  BIPOP-CMA-ES   pycma fmin2(bipop=True), 9 restarts                          1  (Hansen 2009)
References run with the same seeds: MS-TRF and CMA-ES+TRF (paper settings).

Protocol (no tuning on test data):
  tune  seeds 1000-1009 (independent streams): Study 2 WH model at 30 000 evaluations and
        Study 1 at 1 FWHM at 15 000, every configuration + the two references.
  select per family (DE incl. L-SHADE, PSO, GWO, CMA-ES incl. BIPOP): best-known = lowest
        deviance over every configuration and reference on that dataset; reached = delta <= 1.
        Rank by (1) reached-minimum runs over both tuning datasets (of 20), (2) median delta
        over those 20 runs, (3) median delta on Study 2 WH, (4) config id.
        Written to <out>/tuning_summary.csv and <out>/best_configs.json.
  test  seeds 0-29 (the paper's datasets, independent streams), best config per family:
        Study 2 free / shared_eta / wh at 30 000, Study 2 wh at 60 000,
        Study 1 at 0.5 / 1 / 2 FWHM at 15 000.
        MS-TRF and CMA-ES+TRF on these datasets are already in results/revision/.

Usage:
  python examples/hp_runs.py [--out results/revision/hp] [--phase all|tune|test]
                             [--tune-seeds 10] [--test-seeds 30] [--budget-scale 1.0]
--budget-scale and fewer seeds are for smoke tests only.
"""
import argparse
import datetime
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import pilot  # noqa: E402  (sets BLAS threads to 1 before numpy is imported)
import envinfo  # noqa: E402
import full_study as fs  # noqa: E402
import details_io  # noqa: E402
import numpy as np  # noqa: E402
from multiprocessing import Pool  # noqa: E402
from thinfit import synth, run, stream_seeds  # noqa: E402

OBJECTIVE = "deviance"
TUNE_SEED0 = 1000
FAMILIES = ["DE", "PSO", "GWO", "CMA-ES"]
REFERENCES = ["MS-TRF", "CMA-ES+TRF"]

# dataset -> (study, width model or separation, nominal budget)
DATASETS = {
    "s2_free_30k": ("study2", "free", 30000),
    "s2_shared_eta_30k": ("study2", "shared_eta", 30000),
    "s2_wh_30k": ("study2", "wh", 30000),
    "s2_wh_60k": ("study2", "wh", 60000),
    "s1_0.5_15k": ("study1", 0.5, 15000),
    "s1_1.0_15k": ("study1", 1.0, 15000),
    "s1_2.0_15k": ("study1", 2.0, 15000),
}
TUNE_DATASETS = ["s2_wh_30k", "s1_1.0_15k"]
TEST_DATASETS = ["s2_free_30k", "s2_shared_eta_30k", "s2_wh_30k", "s2_wh_60k",
                 "s1_0.5_15k", "s1_1.0_15k", "s1_2.0_15k"]
# CPU seconds per fit at the nominal budget (medians of results/revision), only for the ETA
COST = {"study2": 95.0 / 30000, "study1": 5.0 / 15000}


def _cfg(cid, family, method, kw, default=False, source=""):
    return dict(id=cid, family=family, method=method, kw=kw, default=default, source=source)


def build_configs():
    c = []
    for pop in (20, 50, 100):
        for F in (0.5, 0.8):
            for CR in (0.1, 0.9):
                c.append(_cfg(f"DE_p{pop}_F{F}_CR{CR}", "DE", "DE", dict(pop=pop, F=F, CR=CR),
                              default=(pop, F, CR) == (100, 0.5, 0.9), source="Storn & Price 1997"))
    c.append(_cfg("L-SHADE", "DE", "L-SHADE", {}, source="Tanabe & Fukunaga 2014"))
    inertia = {"const": dict(w=0.7298, c1=1.49618, c2=1.49618),
               "lin": dict(w=0.9, w_end=0.4, c1=2.0, c2=2.0)}
    for sw in (20, 40, 100):
        for iname, ikw in inertia.items():
            for vmax in (0.2, None):
                c.append(_cfg(f"PSO_s{sw}_{iname}_v{vmax if vmax else 'none'}", "PSO", "PSO",
                              dict(swarm=sw, vmax=vmax, **ikw),
                              default=(sw, iname, vmax) == (40, "const", 0.2),
                              source="Clerc & Kennedy 2002" if iname == "const" else "Shi & Eberhart 1998"))
    for pack in (10, 30, 50):
        c.append(_cfg(f"GWO_n{pack}", "GWO", "GWO", dict(pack=pack), default=pack == 30,
                      source="Mirjalili et al. 2014"))
    for s0 in (0.1, 0.3, 0.5):
        for mult in (1, 2, 4):
            c.append(_cfg(f"CMA-ES_sig{s0}_pop{mult}x", "CMA-ES", "CMA-ES", dict(sigma0=s0, popsize_mult=mult),
                          default=(s0, mult) == (0.3, 1), source="Auger & Hansen 2005 (IPOP)"))
    c.append(_cfg("BIPOP-CMA-ES", "CMA-ES", "BIPOP-CMA-ES", dict(sigma0=0.2), source="Hansen 2009"))
    for m in REFERENCES:
        c.append(_cfg(m, "reference", m, {}, default=True, source="paper"))
    return c


CONFIGS = {c["id"]: c for c in build_configs()}


def method_kwargs(cfg, dim):
    """Keyword arguments for thinfit.run; popsize_mult -> pycma popsize (default 4 + floor(3 ln n))."""
    kw = dict(cfg["kw"])
    mult = kw.pop("popsize_mult", 1)
    if mult != 1:
        kw["popsize"] = int(mult * (4 + int(3 * np.log(dim))))
    return kw


def make_data(dataset, seed):
    study, arg, _ = DATASETS[dataset]
    data_seed, opt_seed = stream_seeds(seed, True)
    if study == "study2":
        model, truth, _ = synth.full_pattern(width_model=arg, seed=data_seed, objective_type=OBJECTIVE)
    else:
        model, truth, _ = synth.overlap_pair(separation_fwhm=arg, seed=data_seed, objective_type=OBJECTIVE)
    return model, truth, opt_seed


def fit_hp(dataset, config, seed, budget, details=None):
    cfg = CONFIGS[config]
    study, arg, nominal = DATASETS[dataset]
    model, truth, opt_seed = make_data(dataset, seed)
    res = run(cfg["method"], model, budget, seed=opt_seed, **method_kwargs(cfg, model.dim))
    pilot.fit_details(details, res, model, budget)
    if details is not None:
        details["bipop_calls"] = int(res.info.get("bipop_calls", 0))
    extra = dict(dataset=dataset, config=config, family=cfg["family"], seed=seed,
                 width_model=arg if study == "study2" else "",
                 separation_fwhm=arg if study == "study1" else "", dim=model.dim,
                 budget=budget, budget_nominal=nominal, default_config=cfg["default"])
    row = pilot._xrd_row(model, truth, res, extra)
    row["cma_restarts"] = len(res.info.get("cma_popsizes", []))
    row["independent_streams"] = True
    return row


COLUMNS = (["dataset", "config", "family", "method", "seed", "width_model", "separation_fwhm", "dim",
            "budget_nominal", "default_config"] + fs.XRD_COMMON + ["cma_restarts", "independent_streams"]
           + fs.TAIL)
KEYS = ["dataset", "config", "seed"]


# ------------------------------------------------------------------ selection
def tuning_summary(rows):
    """rows: tuning CSV as a DataFrame. Returns (per-config summary DataFrame, best config per family)."""
    import pandas as pd
    d = rows.copy()
    d["best_known"] = d.groupby(["dataset", "seed"]).chi2.transform("min")
    d["delta"] = d.chi2 - d.best_known
    d["reached"] = d.delta <= 1.0
    out = []
    for cid, g in d.groupby("config"):
        cfg = CONFIGS[cid]
        rec = dict(config=cid, family=cfg["family"], method=cfg["method"], default=cfg["default"],
                   reached_total=int(g.reached.sum()), n=len(g), median_delta=float(g.delta.median()))
        for ds in TUNE_DATASETS:
            h = g[g.dataset == ds]
            rec[f"reached_{ds}"] = int(h.reached.sum())
            rec[f"median_delta_{ds}"] = float(h.delta.median()) if len(h) else np.nan
        out.append(rec)
    s = pd.DataFrame(out)
    s = s.sort_values(["family", "reached_total", "median_delta", f"median_delta_{TUNE_DATASETS[0]}", "config"],
                      ascending=[True, False, True, True, True]).reset_index(drop=True)
    s["rank_in_family"] = s.groupby("family").cumcount() + 1
    best = {fam: s[s.family == fam].iloc[0].config for fam in FAMILIES if (s.family == fam).any()}
    return s, best


def select(out, n_tune):
    import pandas as pd
    d = pd.read_csv(os.path.join(out, "tune.csv"))
    expected = len(TUNE_DATASETS) * len(CONFIGS) * n_tune
    if len(d) != expected or d.duplicated(KEYS).any():
        sys.exit(f"ERROR: tuning incomplete ({len(d)} of {expected} rows); cannot select")
    s, best = tuning_summary(d)
    s.to_csv(os.path.join(out, "tuning_summary.csv"), index=False, lineterminator="\n")
    path = os.path.join(out, "best_configs.json")
    rec = dict(best=best, rule="rank by reached-minimum runs (delta <= 1) over both tuning datasets, "
                               "then median delta over those runs, then median delta on s2_wh_30k, then id",
               tune_seeds=[TUNE_SEED0, TUNE_SEED0 + n_tune - 1], tune_datasets=TUNE_DATASETS)
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            old = json.load(fh)
        if old["best"] != best:
            sys.exit(f"ERROR: {path} ({old['best']}) disagrees with the tuning data ({best})")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(rec, fh, indent=2)
    print(s.to_string(index=False), flush=True)
    print("best per family:", best, flush=True)
    return best


# ------------------------------------------------------------------ runner
def budget_of(dataset, scale):
    return max(int(round(DATASETS[dataset][2] * scale)), 60)


def tasks_for(datasets, configs, seeds, scale):
    t = []
    for k in seeds:
        for ds in datasets:
            for cid in configs:
                b = budget_of(ds, scale)
                t.append(((ds, cid, k), (ds, cid, k, b), COST[DATASETS[ds][0]] * b))
    return t


def run_task(job):
    i, args = job
    t0 = time.perf_counter()
    details = {}
    row = fit_hp(*args, details=details)
    return i, row, details, time.perf_counter() - t0


def run_phase(pool, name, out, tasks, run_id, scale):
    path, dpath = os.path.join(out, f"{name}.csv"), os.path.join(out, f"{name}_details.jsonl.gz")
    kept = details_io.repair_details(dpath)
    done = fs.load_done(path, COLUMNS, KEYS)
    todo = [t for t in tasks if fs._key(t[0]) not in done]
    print(f"{name}: {len(tasks) - len(todo)} done, {len(todo)} to do ({kept} detail records on file); "
          f"estimate {fs.hms(sum(t[2] for t in todo) / pilot.N_PROCS)}", flush=True)
    if not todo:
        return
    writer = fs.CsvAppender(path, COLUMNS)
    t_start, left, done_c = time.perf_counter(), sum(t[2] for t in todo), 0.0
    jobs = [(i, t[1]) for i, t in enumerate(todo)]
    for j, (i, row, details, sec) in enumerate(pool.imap_unordered(run_task, jobs, chunksize=1), 1):
        key, _, c = todo[i]
        row["objective_type"], row["run_id"] = OBJECTIVE, run_id
        row["finished"] = datetime.datetime.now().isoformat(timespec="seconds")
        record = {k: row[k] for k in KEYS}
        record.update(part=name, run_id=run_id, budget_scale=scale, **details)
        details_io.append_record(dpath, record)  # side file first, then the CSV row
        writer.append(row)
        done_c, left = done_c + c, left - c
        el = time.perf_counter() - t_start
        rate = done_c / el if el else 0.0
        print(f"[{datetime.datetime.now():%H:%M:%S}] {name} {j:>4}/{len(todo):<4} {' | '.join(map(str, key)):38s} "
              f"fit {sec:6.1f} s | evals {row['evals_used']:>6} | elapsed {fs.hms(el)} | "
              f"ETA {fs.hms(left / rate if rate else 0)}", flush=True)
    print(f"--- {name} complete at {datetime.datetime.now():%Y-%m-%d %H:%M}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "revision", "hp"))
    ap.add_argument("--phase", choices=["all", "tune", "test"], default="all")
    ap.add_argument("--tune-seeds", type=int, default=10)
    ap.add_argument("--test-seeds", type=int, default=30)
    ap.add_argument("--budget-scale", type=float, default=1.0, help="smoke tests only")
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    if os.path.normcase(out).startswith(os.path.normcase(os.path.join(ROOT, "results", "full"))):
        sys.exit("ERROR: must not write into results/full/")
    os.makedirs(out, exist_ok=True)
    log = open(os.path.join(out, "hp_runs.log"), "a", encoding="utf-8")
    sys.stdout, sys.stderr = fs.Tee(sys.__stdout__, log), fs.Tee(sys.__stderr__, log)
    run_id = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    print("=" * 78)
    print(envinfo.record(out, "hp_runs.py " + " ".join(sys.argv[1:]), pilot.N_PROCS))
    print(f"budget_scale = {a.budget_scale}, tune seeds {TUNE_SEED0}..{TUNE_SEED0 + a.tune_seeds - 1}, "
          f"test seeds 0..{a.test_seeds - 1}, {len(CONFIGS)} configurations", flush=True)
    print("=" * 78, flush=True)
    t0 = time.perf_counter()
    tune_tasks = tasks_for(TUNE_DATASETS, list(CONFIGS), range(TUNE_SEED0, TUNE_SEED0 + a.tune_seeds),
                           a.budget_scale)
    n_test = len(TEST_DATASETS) * len(FAMILIES) * a.test_seeds
    print(f"{pilot.N_PROCS} workers; tuning {len(tune_tasks)} fits, test {n_test} fits; first estimate "
          f"tune {fs.hms(sum(t[2] for t in tune_tasks) / pilot.N_PROCS)}, test about "
          f"{fs.hms(sum(COST[DATASETS[d][0]] * budget_of(d, a.budget_scale) for d in TEST_DATASETS) * len(FAMILIES) * a.test_seeds / pilot.N_PROCS)}",
          flush=True)
    with Pool(pilot.N_PROCS) as pool:
        if a.phase in ("all", "tune"):
            run_phase(pool, "tune", out, tune_tasks, run_id, a.budget_scale)
        if a.phase in ("all", "test"):
            best = select(out, a.tune_seeds)
            test_tasks = tasks_for(TEST_DATASETS, [best[f] for f in FAMILIES], range(a.test_seeds), a.budget_scale)
            run_phase(pool, "test", out, test_tasks, run_id, a.budget_scale)
    print(f"ALL DONE in {fs.hms(time.perf_counter() - t0)}", flush=True)


if __name__ == "__main__":
    main()
