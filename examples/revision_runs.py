"""JAP revision runs with independent random streams (data and optimizer seeds from
SeedSequence(k).spawn(2)). Crash-safe and resumable, like full_study.py. Never writes to
results/full/.

Parts:
  study1      overlapping pair, 3 separations x 6 methods x 30 seeds, 15 000 evaluations
  study2_30k  whole pattern, 3 width models x 6 methods x 30 seeds, 30 000 evaluations
Both use the Poisson deviance, as the full study did.

Outputs in <out> (default results/revision/):
  <part>.csv                 one row per fit (full-study columns + evals_used, independent_streams)
  <part>_details.jsonl.gz    one record per fit: key, best-fit vector in physical units with
                             parameter names, convergence history [evals, best_f], MS-TRF restarts,
                             TRF runs, CMA-ES restarts and population size per restart
  environment.txt            environment of every run
Usage:
  python examples/revision_runs.py [--only study1,study2_30k] [--seeds 30] [--out results/revision]
                                   [--log results/revision/revision_runs.log] [--legacy-streams]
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
import details_io  # noqa: E402
from multiprocessing import Pool  # noqa: E402

OBJECTIVE = "deviance"
SEPARATIONS = (0.5, 1.0, 2.0)
WIDTH_MODELS = ("free", "shared_eta", "wh")
EXTRA = ["independent_streams"]


def build_parts(seeds, independent):
    s1 = [((s, m, k), "fit_study1", (s, k, m, 15000, OBJECTIVE, independent), 3.1)
          for k in seeds for s in SEPARATIONS for m in pilot.XRD_METHODS]
    s2 = [((wm, m, k), "fit_study2", (wm, k, m, 30000, OBJECTIVE, independent), 66.0)
          for k in seeds for wm in WIDTH_MODELS for m in pilot.XRD_METHODS]
    return [fs._part("study1", "study1", 15000, ["separation_fwhm", "method", "seed"],
                     ["separation_fwhm", "seed", "method"] + fs.XRD_COMMON + EXTRA + fs.TAIL, s1),
            fs._part("study2_30k", "study2", 30000, ["width_model", "method", "seed"],
                     ["width_model", "dim", "seed", "method"] + fs.XRD_COMMON + EXTRA + fs.TAIL, s2)]


def run_task(job):
    i, fn, args = job
    t0 = time.perf_counter()
    details = {}
    row = getattr(pilot, fn)(*args, details=details)
    return i, row, details, time.perf_counter() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "revision"))
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--only", default="")
    ap.add_argument("--log", default="")
    ap.add_argument("--legacy-streams", action="store_true",
                    help="data and optimizer share default_rng(seed), as in results/full (for checks only)")
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    if os.path.normcase(out).startswith(os.path.normcase(os.path.join(ROOT, "results", "full"))):
        sys.exit("ERROR: revision runs must not write into results/full/")
    os.makedirs(out, exist_ok=True)
    log_path = a.log or os.path.join(out, "revision_runs.log")
    log = open(log_path, "a", encoding="utf-8")
    sys.stdout = fs.Tee(sys.__stdout__, log)
    sys.stderr = fs.Tee(sys.__stderr__, log)
    independent = not a.legacy_streams
    run_id = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    print("=" * 78)
    print(envinfo.record(out, "revision_runs.py " + " ".join(sys.argv[1:]), pilot.N_PROCS))
    print(f"independent_streams = {independent}")
    print("=" * 78, flush=True)
    parts = build_parts(range(a.seeds), independent)
    if a.only:
        wanted = [s.strip() for s in a.only.split(",") if s.strip()]
        unknown = set(wanted) - {p["name"] for p in parts}
        if unknown:
            sys.exit(f"ERROR: unknown part(s) {sorted(unknown)}")
        parts = [p for p in parts if p["name"] in wanted]
    for p in parts:
        p["path"] = os.path.join(out, f"{p['name']}.csv")
        p["details"] = os.path.join(out, f"{p['name']}_details.jsonl.gz")
        kept = details_io.repair_details(p["details"])
        done = fs.load_done(p["path"], p["columns"], p["keys"])
        p["todo"] = [t for t in p["tasks"] if fs._key(t[0]) not in done]
        print(f"{p['name']:11s}: {len(p['tasks']) - len(p['todo']):>5} done, {len(p['todo']):>5} to do "
              f"({kept} detail records on file)", flush=True)
    total_cost = sum(t[3] for p in parts for t in p["todo"])
    print(f"{pilot.N_PROCS} workers; first estimate {fs.hms(total_cost / pilot.N_PROCS)}", flush=True)
    t_start, cost_done, cost_left = time.perf_counter(), 0.0, total_cost
    with Pool(pilot.N_PROCS) as pool:
        for p in parts:
            if not p["todo"]:
                print(f"{p['name']}: already complete", flush=True)
                continue
            writer = fs.CsvAppender(p["path"], p["columns"])
            jobs = [(i, t[1], t[2]) for i, t in enumerate(p["todo"])]
            n, part_left = len(jobs), sum(t[3] for t in p["todo"])
            print(f"--- {p['name']} ({n} fits) started {datetime.datetime.now():%Y-%m-%d %H:%M}", flush=True)
            for j, (i, row, details, sec) in enumerate(pool.imap_unordered(run_task, jobs, chunksize=1), 1):
                key, _, _, c = p["todo"][i]
                row["objective_type"], row["independent_streams"] = OBJECTIVE, independent
                row.setdefault("budget", p["budget"])
                row["run_id"], row["finished"] = run_id, datetime.datetime.now().isoformat(timespec="seconds")
                record = {k: row[k] for k in p["keys"]}
                record.update(part=p["name"], independent_streams=independent, run_id=run_id, **details)
                details_io.append_record(p["details"], record)  # side file first, then the CSV row
                writer.append(row)
                cost_done, cost_left, part_left = cost_done + c, cost_left - c, part_left - c
                el = time.perf_counter() - t_start
                rate = cost_done / el if el > 0 else 0.0
                print(f"[{datetime.datetime.now():%H:%M:%S}] {p['name']:10s} {j:>4}/{n:<4} "
                      f"{' | '.join(str(v) for v in key):34s} fit {sec:6.1f} s | evals {row['evals_used']:>6} | "
                      f"elapsed {fs.hms(el)} | part ETA {fs.hms(part_left / rate if rate else 0)} | "
                      f"total ETA {fs.hms(cost_left / rate if rate else 0)}", flush=True)
            print(f"--- {p['name']} complete at {datetime.datetime.now():%Y-%m-%d %H:%M}", flush=True)
    print(f"ALL DONE in {fs.hms(time.perf_counter() - t_start)}", flush=True)


if __name__ == "__main__":
    main()
