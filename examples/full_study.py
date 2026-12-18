"""Full study: 30 seeds for studies 1-5 plus the study-2 budget sweep. Crash-safe and resumable.

Order: study 4, study 5, study 1, study 3, study 2 at 30k, then the 10k and 60k sweeps.
Every finished fit is appended to <out>/<part>.csv at once (flushed to disk); on restart,
fits already in the CSV are skipped, so an interrupted run continues where it stopped.
A partially written last line (power loss) is trimmed on restart.

Usage:
  python examples/full_study.py [--out results/full] [--seeds 30] [--objective neyman|deviance]
                                [--budget-scale 1.0] [--only study4,study5,...] [--log FILE]
                                [--no-commit]
--budget-scale only exists for quick tests (e.g. 0.02); the study uses 1.0.
After each part finishes, its CSV is committed to git (unless --no-commit).
Statistics, figures and README: examples/analyze_full.py.
"""
import argparse
import csv
import datetime
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import pilot  # noqa: E402  (sets BLAS threads to 1 before numpy is imported)
import envinfo  # noqa: E402
from multiprocessing import Pool  # noqa: E402

XRD_COMMON = ["chi2", "chi2_true", "chi2_red", "evals", "evals_used", "seconds", "max_fwhm_rel_err",
              "max_pos_err_deg", "recovered", "PbS(400)_fwhm_rel_err", "ZnO(103)_fwhm_rel_err",
              "ZnO_D_fit", "ZnO_D_true", "ZnO_eps_fit", "ZnO_eps_true",
              "PbS_D_fit", "PbS_D_true", "PbS_eps_fit", "PbS_eps_true"]
TAIL = ["objective_type", "budget", "run_id", "finished"]
STUDY4_METHODS = ["CMA-ES+TRF", "MS-TRF"]  # MS-TRF is the reference optimizer
SEPARATIONS = (0.5, 1.0, 2.0)
URBACH = (0.03, 0.08, 0.15)
WIDTH_MODELS = ("free", "shared_eta", "wh")

# Per-fit cost (CPU seconds on an i7-10750H at the stated budget), only for the ETA.
COST = {"study1": (3.1, 15000), "study2": (66.0, 30000), "study3": (1.5, 5000),
        "study4": (65.0, 30000), "study5": (0.7, 8000)}


def _part(name, study, budget, keys, columns, tasks):
    return dict(name=name, study=study, budget=budget, keys=keys, columns=columns, tasks=tasks)


def build_parts(seeds, objective, scale):
    """Parts in run order. A task is (key values, function name, args, cost estimate)."""
    def b(n):
        return max(int(round(n * scale)), 50)

    def cost(study, budget, cheap=False):
        c, ref = COST[study]
        return 0.01 if cheap else c * budget / ref

    parts = []
    bud = b(30000)
    t = [((sc, ft, m, k), "fit_study4", (sc, ft, k, bud, m, objective, False, True), cost("study4", bud))
         for k in seeds for sc, (_, fits) in pilot.STUDY4.items() for ft in fits for m in STUDY4_METHODS]
    parts.append(_part("study4", "study4", bud, ["scenario", "fit_type", "method", "seed"],
                       ["scenario", "fit_type", "method", "seed", "dim", "chi2", "chi2_red",
                        "chi2_pvalue", "chi2_true", "evals", "evals_used", "seconds"]
                       + [f"{p}_{q}" for p in ("ZnO", "PbS")
                          for q in ("D_fit", "D_true", "D_rel_err", "eps_fit", "eps_true", "eps_rel_err")]
                       + ["ZnO00l_D_fit", "ZnO00l_eps_fit"]
                       + [f"{lab}_{q}" for lab in ("PbS(400)", "ZnO(103)")
                          for q in ("fwhm_fit", "fwhm_true", "fwhm_rel_err")] + TAIL, t))
    bud = b(8000)
    t = [((sc, ft, k), "fit_study5", (sc, k, ft, bud, False, True),
          cost("study5", bud, cheap=ft.startswith("tangent")))
         for k in seeds for sc in pilot.STUDY5 for ft in pilot.study5_fit_types(sc)]
    parts.append(_part("study5", "study5", bud, ["scenario", "fit_type", "seed"],
                       ["scenario", "fit_type", "seed", "eg_fit", "eg_true", "eg_err_meV", "eu_fit",
                        "eu_true", "eu_err_pct", "fit_m", "dim", "chi2", "chi2_red", "chi2_pvalue",
                        "bic", "evals", "evals_used", "seconds"] + TAIL, t))
    bud = b(15000)
    t = [((s, m, k), "fit_study1", (s, k, m, bud, objective, False, True), cost("study1", bud))
         for k in seeds for s in SEPARATIONS for m in pilot.XRD_METHODS]
    parts.append(_part("study1", "study1", bud, ["separation_fwhm", "method", "seed"],
                       ["separation_fwhm", "seed", "method"] + XRD_COMMON + TAIL, t))
    bud = b(5000)
    t = [((eu, m, k), "fit_study3", (eu, k, m, bud, False, True),
          cost("study3", bud, cheap=m == pilot.TANGENT))
         for k in seeds for eu in URBACH for m in [pilot.TANGENT] + pilot.EDGE_METHODS]
    parts.append(_part("study3", "study3", bud, ["eu_true", "method", "seed"],
                       ["eu_true", "seed", "method", "eg_fit", "eu_fit", "eg_true", "chi2", "evals",
                        "evals_used", "seconds"] + TAIL, t))
    for label, nominal in (("30k", 30000), ("10k", 10000), ("60k", 60000)):
        bud = b(nominal)
        t = [((wm, m, k), "fit_study2", (wm, k, m, bud, objective, False, True), cost("study2", bud))
             for k in seeds for wm in WIDTH_MODELS for m in pilot.XRD_METHODS]
        parts.append(_part(f"study2_{label}", "study2", bud, ["width_model", "method", "seed"],
                           ["width_model", "dim", "seed", "method"]
                           + [c for c in XRD_COMMON] + [c for c in TAIL], t))
    return parts


# ---------------------------------------------------------------- crash-safe CSV
def _key(values):
    return tuple(str(v) for v in values)


def load_done(path, columns, keys):
    """Keys of rows already in `path`; trims a partial last line; checks the header."""
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return set()
    with open(path, "rb") as fh:
        data = fh.read()
    if not data.endswith(b"\n"):  # interrupted while writing the last row
        data = data[:data.rfind(b"\n") + 1]
        with open(path, "wb") as fh:
            fh.write(data)
        print(f"  trimmed a partial last line in {path}", flush=True)
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    if not rows:
        return set()
    if rows[0] != columns:
        sys.exit(f"ERROR: the header of {path} does not match this version of full_study.py.\n"
                 f"Move the file away (or use another --out) and start again.")
    bad = [i for i, r in enumerate(rows[1:], 1) if len(r) != len(columns)]
    if bad:
        sys.exit(f"ERROR: malformed rows {bad[:5]} in {path}; inspect the file before resuming.")
    idx = [columns.index(k) for k in keys]
    return {tuple(r[i] for i in idx) for r in rows[1:]}


class CsvAppender:
    def __init__(self, path, columns):
        self.path, self.columns = path, columns
        if not os.path.exists(path) or os.path.getsize(path) == 0:
            with open(path, "w", newline="", encoding="utf-8") as fh:
                csv.writer(fh).writerow(columns)
                fh.flush()
                os.fsync(fh.fileno())

    def append(self, row):
        with open(self.path, "a", newline="", encoding="utf-8") as fh:
            csv.DictWriter(fh, fieldnames=self.columns, restval="", extrasaction="raise").writerow(row)
            fh.flush()
            os.fsync(fh.fileno())


# ---------------------------------------------------------------- workers and logging
def run_task(job):
    i, fn, args = job
    t0 = time.perf_counter()
    row = getattr(pilot, fn)(*args)
    return i, row, time.perf_counter() - t0


class Tee:
    """Write to the console and a log file (UTF-8), flushing every line."""

    def __init__(self, stream, fh):
        self.stream, self.fh = stream, fh

    def write(self, s):
        try:
            self.stream.write(s)
        except UnicodeEncodeError:
            self.stream.write(s.encode("ascii", "replace").decode("ascii"))
        self.fh.write(s)
        self.stream.flush()
        self.fh.flush()

    def flush(self):
        self.stream.flush()
        self.fh.flush()


def hms(sec):
    sec = max(int(sec), 0)
    return f"{sec // 3600}:{sec % 3600 // 60:02d}:{sec % 60:02d}"


def git_commit(paths, message):
    try:
        subprocess.run(["git", "add", "--"] + paths, cwd=ROOT, check=True, capture_output=True)
        r = subprocess.run(["git", "commit", "-m", message, "--"] + paths, cwd=ROOT,
                           capture_output=True, text=True)
        print(f"  git: {'committed' if r.returncode == 0 else 'nothing committed'} ({message})", flush=True)
    except (OSError, subprocess.SubprocessError) as exc:
        print(f"  git commit skipped: {exc}", flush=True)


def describe_task(part, key):
    if part["study"] == "study4":
        sc, ft, m, k = key
        return f"{sc} | seed {k} | {ft} | {m}"
    if part["study"] == "study5":
        sc, ft, k = key
        return f"{sc} | seed {k} | {ft}"
    a, m, k = key
    label = {"study1": "sep {} FWHM", "study3": "Eu {}", "study2": "{}"}[part["study"]].format(a)
    return f"{label} | seed {k} | {m}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "full"))
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--objective", choices=["neyman", "deviance"], default="neyman",
                    help="XRD objective for studies 1, 2 and 4")
    ap.add_argument("--budget-scale", type=float, default=1.0)
    ap.add_argument("--only", default="", help="comma-separated part names, e.g. study4,study5")
    ap.add_argument("--log", default="")
    ap.add_argument("--no-commit", action="store_true")
    a = ap.parse_args()

    out = os.path.abspath(a.out)
    os.makedirs(out, exist_ok=True)
    if a.log:
        os.makedirs(os.path.dirname(os.path.abspath(a.log)), exist_ok=True)
        log = open(a.log, "a", encoding="utf-8")
        sys.stdout = Tee(sys.__stdout__, log)
        sys.stderr = Tee(sys.__stderr__, log)  # tracebacks go to the log too

    run_id = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    command = "full_study.py " + " ".join(sys.argv[1:])
    print("=" * 78)
    print(envinfo.record(out, command, pilot.N_PROCS))
    print("=" * 78, flush=True)

    parts = build_parts(range(a.seeds), a.objective, a.budget_scale)
    if a.only:
        wanted = [s.strip() for s in a.only.split(",") if s.strip()]
        unknown = set(wanted) - {p["name"] for p in parts}
        if unknown:
            sys.exit(f"ERROR: unknown part(s) {sorted(unknown)}; choose from {[p['name'] for p in parts]}")
        parts = [p for p in parts if p["name"] in wanted]

    # what is left to do
    for p in parts:
        p["path"] = os.path.join(out, f"{p['name']}.csv")
        done = load_done(p["path"], p["columns"], p["keys"])
        p["todo"] = [t for t in p["tasks"] if _key(t[0]) not in done]
        print(f"{p['name']:11s} budget {p['budget']:>6}: {len(p['tasks']) - len(p['todo']):>5} done, "
              f"{len(p['todo']):>5} to do", flush=True)
    total_cost = sum(t[3] for p in parts for t in p["todo"])
    print(f"objective {a.objective}; {pilot.N_PROCS} workers; first estimate "
          f"{hms(total_cost / pilot.N_PROCS)}", flush=True)

    t_start = time.perf_counter()
    cost_done = 0.0
    cost_left = total_cost
    with Pool(pilot.N_PROCS) as pool:
        for p in parts:
            if not p["todo"]:
                print(f"{p['name']}: already complete", flush=True)
                continue
            writer = CsvAppender(p["path"], p["columns"])
            part_left = sum(t[3] for t in p["todo"])
            jobs = [(i, t[1], t[2]) for i, t in enumerate(p["todo"])]
            n = len(jobs)
            print(f"--- {p['name']} ({n} fits) started {datetime.datetime.now():%Y-%m-%d %H:%M}", flush=True)
            for j, (i, row, sec) in enumerate(pool.imap_unordered(run_task, jobs, chunksize=1), 1):
                key, _, _, c = p["todo"][i]
                row.setdefault("budget", p["budget"])
                row["objective_type"] = a.objective if p["study"] in ("study1", "study2", "study4") else ""
                row["run_id"] = run_id
                row["finished"] = datetime.datetime.now().isoformat(timespec="seconds")
                writer.append(row)
                cost_done += c
                cost_left -= c
                part_left -= c
                elapsed = time.perf_counter() - t_start
                rate = cost_done / elapsed if elapsed > 0 else 0.0
                eta_part = part_left / rate if rate > 0 else float("nan")
                eta_all = cost_left / rate if rate > 0 else float("nan")
                print(f"[{datetime.datetime.now():%H:%M:%S}] {p['name']:10s} {j:>4}/{n:<4} "
                      f"{describe_task(p, key):48s} fit {sec:6.1f} s | elapsed {hms(elapsed)} | "
                      f"part ETA {hms(eta_part)} | total ETA {hms(eta_all)}", flush=True)
            print(f"--- {p['name']} complete at {datetime.datetime.now():%Y-%m-%d %H:%M}", flush=True)
            if not a.no_commit:
                git_commit([p["path"], os.path.join(out, "environment.txt")],
                           f"Full study: {p['name']} complete ({len(p['tasks'])} fits, "
                           f"objective {a.objective})")
    print(f"ALL DONE in {hms(time.perf_counter() - t_start)}. "
          f"Next: python examples/analyze_full.py", flush=True)


if __name__ == "__main__":
    main()
