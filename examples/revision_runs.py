"""JAP revision: re-run of every study with independent random streams and the fixed methods
(budget-filling CMA-ES+TRF, per-restart CMA-ES seeds). Crash-safe and resumable; never writes
to results/full/.

Parts, in run order (designs and budgets as in the paper):
  study1      overlapping pair, 3 separations x 6 methods, 15 000 evaluations
  study2_30k  whole pattern, 3 width models x 6 methods, 30 000
  study4      XRD misspecification, 10 configs x (CMA-ES+TRF, MS-TRF), 30 000
  study2_10k  as study2_30k at 10 000
  study2_60k  as study2_30k at 60 000
  study8      semi-real RRUFF overlap, 3 separations x 2 models x (MS-TRF, CMA-ES+TRF), 15 000
  study6      single-peak Scherrer, 6 scenarios x 5 peak variants, MS-TRF 3 000
  study3      absorption edge, 3 Eu x (tangent, MS-TRF, DE, CMA-ES), 5 000
  study5      edge misspecification, tangents + MS-TRF 8 000
  study7      Tauc conventions T1-T3 (no optimizer)
All with 30 seeds (0-29), XRD objective = Poisson deviance.

Outputs in <out> (default results/revision/):
  <part>.csv                 one row per fit: the columns of the original runner
                             (full_study.py / extra_studies.py) + independent_streams, legacy_methods
  <part>_details.jsonl.gz    one record per fit (studies with an optimizer): best-fit vector in
                             physical units with names, convergence history, MS-TRF / hybrid TRF
                             restarts, CMA-ES restarts, populations and pycma seeds
  environment.txt, revision_runs.log
Usage:
  python examples/revision_runs.py [--only study1,...] [--seeds 30] [--out results/revision]
                                   [--legacy-streams] [--legacy-methods]
--legacy-streams / --legacy-methods reproduce the original behaviour (for checks only).
"""
import argparse
import datetime
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import pilot  # noqa: E402  (sets BLAS threads to 1 before numpy is imported)
import envinfo  # noqa: E402
import full_study as fs  # noqa: E402
import extra_studies as ex  # noqa: E402
import details_io  # noqa: E402
from multiprocessing import Pool  # noqa: E402

OBJECTIVE = "deviance"
ORDER = ["study1", "study2_30k", "study4", "study2_10k", "study2_60k", "study8", "study6",
         "study3", "study5", "study7"]
EXTRA = ["independent_streams", "legacy_methods"]
XRD_PARTS = {"study1", "study2_10k", "study2_30k", "study2_60k", "study4", "study6", "study8"}


def _columns():
    """Key and column lists of the original runners, so the CSV layouts stay comparable."""
    cols = {p["name"]: (p["keys"], p["columns"]) for p in fs.build_parts(range(1), OBJECTIVE, 1.0)}
    cols.update({p["name"]: (p["keys"], p["columns"]) for p in ex.build_parts(range(1))})
    return cols


def build_parts(seeds, ind, leg, scale=1.0):
    """Tasks are (key, module, function, args, kwargs, cost estimate in CPU seconds).

    scale multiplies every evaluation budget (only for quick tests; the study uses 1.0).
    """
    f = dict(independent_streams=ind, legacy_methods=leg)

    def b(n):
        return max(int(round(n * scale)), 60)
    t = {}
    t["study1"] = [((s, m, k), "pilot", "fit_study1", (s, k, m, b(15000), OBJECTIVE), f, 3.2)
                   for k in seeds for s in fs.SEPARATIONS for m in pilot.XRD_METHODS]
    for label, bud in (("30k", 30000), ("10k", 10000), ("60k", 60000)):
        t[f"study2_{label}"] = [((wm, m, k), "pilot", "fit_study2", (wm, k, m, b(bud), OBJECTIVE), f, 66.0 * bud / 30000)
                                for k in seeds for wm in fs.WIDTH_MODELS for m in pilot.XRD_METHODS]
    t["study4"] = [((sc, ft, m, k), "pilot", "fit_study4", (sc, ft, k, b(30000)),
                    dict(f, method=m, objective_type=OBJECTIVE), 67.0)
                   for k in seeds for sc, (_, fits) in pilot.STUDY4.items() for ft in fits for m in fs.STUDY4_METHODS]
    t["study8"] = [((s, mod, meth, k), "ex", "fit_study8", (s, k, mod, meth, b(ex.STUDY8_BUDGET)), f, 3.5)
                   for k in seeds for s in ex.STUDY8_SEPARATIONS for mod in ex.STUDY8_MODELS for meth in ex.STUDY8_METHODS]
    t["study6"] = [((sc, pk, var, k), "ex", "fit_study6", (sc, k, pk, var, b(ex.STUDY6_BUDGET)), f, 0.45)
                   for k in seeds for sc in pilot.STUDY4 for pk, var in ex.STUDY6_PEAKS]
    t["study3"] = [((eu, m, k), "pilot", "fit_study3", (eu, k, m, b(5000)), f, 0.01 if m == pilot.TANGENT else 1.5)
                   for k in seeds for eu in fs.URBACH for m in [pilot.TANGENT] + pilot.EDGE_METHODS]
    t["study5"] = [((sc, ft, k), "pilot", "fit_study5", (sc, k, ft, b(8000)), f, 0.01 if ft.startswith("tangent") else 0.7)
                   for k in seeds for sc in pilot.STUDY5 for ft in pilot.study5_fit_types(sc)]
    t["study7"] = [((src, cond, conv, m, k), "ex", "fit_study7", (src, cond, k, conv, m),
                    dict(independent_streams=ind), 0.01)
                   for k in seeds for src, cond, _, ms in ex.study7_conditions() for m in ms for conv in ex.CONVENTIONS]
    cols = _columns()
    budgets = {"study1": b(15000), "study2_30k": b(30000), "study2_10k": b(10000), "study2_60k": b(60000),
               "study4": b(30000), "study8": b(ex.STUDY8_BUDGET), "study6": b(ex.STUDY6_BUDGET), "study3": b(5000),
               "study5": b(8000), "study7": 0}
    parts = []
    for name in ORDER:
        keys, columns = cols[name]
        columns = [c for c in columns if c not in fs.TAIL] + EXTRA + fs.TAIL
        parts.append(fs._part(name, name.split("_")[0], budgets[name], keys, columns, t[name]))
    return parts


def run_task(job):
    i, mod, fn, args, kw, with_details = job
    t0 = time.perf_counter()
    func = getattr(pilot if mod == "pilot" else ex, fn)
    details = {} if with_details else None
    row = func(*args, **kw, details=details) if with_details else func(*args, **kw)
    return i, row, details or {}, time.perf_counter() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "revision"))
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--only", default="")
    ap.add_argument("--log", default="")
    ap.add_argument("--legacy-streams", action="store_true")
    ap.add_argument("--legacy-methods", action="store_true")
    ap.add_argument("--budget-scale", type=float, default=1.0, help="quick tests only")
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    if os.path.normcase(out).startswith(os.path.normcase(os.path.join(ROOT, "results", "full"))):
        sys.exit("ERROR: revision runs must not write into results/full/")
    os.makedirs(out, exist_ok=True)
    log = open(a.log or os.path.join(out, "revision_runs.log"), "a", encoding="utf-8")
    sys.stdout = fs.Tee(sys.__stdout__, log)
    sys.stderr = fs.Tee(sys.__stderr__, log)
    ind, leg = not a.legacy_streams, a.legacy_methods
    run_id = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    print("=" * 78)
    print(envinfo.record(out, "revision_runs.py " + " ".join(sys.argv[1:]), pilot.N_PROCS))
    print(f"independent_streams = {ind}, legacy_methods = {leg}, budget_scale = {a.budget_scale}")
    print("=" * 78, flush=True)
    parts = build_parts(range(a.seeds), ind, leg, a.budget_scale)
    if a.only:
        wanted = [s.strip() for s in a.only.split(",") if s.strip()]
        unknown = set(wanted) - {p["name"] for p in parts}
        if unknown:
            sys.exit(f"ERROR: unknown part(s) {sorted(unknown)}; choose from {ORDER}")
        parts = [p for p in parts if p["name"] in wanted]
    for p in parts:
        p["path"] = os.path.join(out, f"{p['name']}.csv")
        p["details"] = os.path.join(out, f"{p['name']}_details.jsonl.gz")
        p["with_details"] = p["name"] != "study7"
        kept = details_io.repair_details(p["details"]) if p["with_details"] else 0
        done = fs.load_done(p["path"], p["columns"], p["keys"])
        p["todo"] = [t for t in p["tasks"] if fs._key(t[0]) not in done]
        print(f"{p['name']:11s}: {len(p['tasks']) - len(p['todo']):>5} done, {len(p['todo']):>5} to do "
              f"({kept} detail records on file)", flush=True)
    total = sum(t[5] for p in parts for t in p["todo"])
    print(f"{pilot.N_PROCS} workers; first estimate {fs.hms(total / pilot.N_PROCS)}", flush=True)
    t_start, cost_done, cost_left = time.perf_counter(), 0.0, total
    with Pool(pilot.N_PROCS) as pool:
        for p in parts:
            if not p["todo"]:
                print(f"{p['name']}: already complete", flush=True)
                continue
            writer = fs.CsvAppender(p["path"], p["columns"])
            jobs = [(i, t[1], t[2], t[3], t[4], p["with_details"]) for i, t in enumerate(p["todo"])]
            n, part_left = len(jobs), sum(t[5] for t in p["todo"])
            print(f"--- {p['name']} ({n} fits) started {datetime.datetime.now():%Y-%m-%d %H:%M}", flush=True)
            for j, (i, row, details, sec) in enumerate(pool.imap_unordered(run_task, jobs, chunksize=1), 1):
                key, _, _, _, _, c = p["todo"][i]
                row["objective_type"] = OBJECTIVE if p["name"] in XRD_PARTS else ""
                row["independent_streams"], row["legacy_methods"] = ind, leg
                row.setdefault("budget", p["budget"])
                row["run_id"], row["finished"] = run_id, datetime.datetime.now().isoformat(timespec="seconds")
                if p["with_details"]:
                    record = {k: row[k] for k in p["keys"]}
                    record.update(part=p["name"], independent_streams=ind, legacy_methods=leg, run_id=run_id,
                                  **details)
                    details_io.append_record(p["details"], record)  # side file first, then the CSV row
                writer.append(row)
                cost_done, cost_left, part_left = cost_done + c, cost_left - c, part_left - c
                el = time.perf_counter() - t_start
                rate = cost_done / el if el > 0 else 0.0
                print(f"[{datetime.datetime.now():%H:%M:%S}] {p['name']:10s} {j:>4}/{n:<4} "
                      f"{' | '.join(str(v) for v in key):40s} fit {sec:6.1f} s | evals {row.get('evals_used', 0)!s:>6} | "
                      f"elapsed {fs.hms(el)} | part ETA {fs.hms(part_left / rate if rate else 0)} | "
                      f"total ETA {fs.hms(cost_left / rate if rate else 0)}", flush=True)
            print(f"--- {p['name']} complete at {datetime.datetime.now():%Y-%m-%d %H:%M}", flush=True)
    print(f"ALL DONE in {fs.hms(time.perf_counter() - t_start)}", flush=True)


if __name__ == "__main__":
    main()
