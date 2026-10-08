"""Additional studies 6-8 for the paper. Crash-safe and resumable, like full_study.py.

Study 6  single-peak Scherrer baseline on the study-4 datasets (S0-S5, seeds 0-29)
Study 7  fairer Tauc baselines (T2 fixed-range, T3 segmented) on the study-3/5 datasets
Study 8  semi-real overlap built from RRUFF zincite R050419 and galena R070325 raw profiles

Usage:
  python examples/extra_studies.py [--only study6,study7,study8] [--seeds 30] [--out results/full]
                                   [--log results/extra_studies.log] [--no-commit]
Each finished fit is appended to <out>/<part>.csv at once; finished fits are skipped on restart.
Statistics, figures and tables: examples/analyze_extra.py.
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
import full_study as fs  # noqa: E402  (CsvAppender, load_done, Tee, hms, git_commit)
import numpy as np  # noqa: E402
from multiprocessing import Pool  # noqa: E402

from thinfit import synth, run  # noqa: E402
from thinfit.profiles import caglioti_fwhm  # noqa: E402
from thinfit.metrics import scherrer_size_nm  # noqa: E402
from thinfit.scherrer import window_model, scherrer_size  # noqa: E402

OBJECTIVE = "deviance"

# ---------------------------------------------------------------- study 6: Scherrer
STUDY6_PEAKS = [("ZnO(002)", "single"), ("ZnO(101)", "single"), ("PbS(200)", "single"),
                ("PbS(400)", "single"), ("PbS(400)", "aware")]  # aware: + ZnO(103) in the window
STUDY6_BUDGET = 3000
STUDY6_HALF_WINDOW = 0.8


def fit_study6(scen, seed, peak, variant, budget=STUDY6_BUDGET):
    """One reflection of one study-4 dataset, fitted alone (or with its neighbour), Scherrer size."""
    distort, _ = pilot.STUDY4[scen]
    data = synth.distorted_pattern(seed=seed, **distort)
    inst = distort.get("instrument")
    labels = [peak] + (["ZnO(103)"] if variant == "aware" else [])
    idx = [data["labels"].index(lab) for lab in labels]
    windows = [data["windows"][i] for i in idx]
    i = idx[0]
    card = float(np.mean(data["windows"][i]))  # windows are card position +- 0.3 deg
    model = window_model(data["x"], data["y"], windows, card, half_window=STUDY6_HALF_WINDOW,
                         objective_type=OBJECTIVE, labels=labels)
    res = run("MS-TRF", model, budget, seed=seed)
    x0, h, w, eta = model.peak_params(res.x)[0]
    w_inst = float(caglioti_fwhm(x0, *inst)) if inst else 0.0
    d_true = (data["d_c_axis"] if data["is_00l"][i] and data["d_c_axis"] else
              data["size_nm"][data["phases"][i]])
    d_a, d_b = scherrer_size(x0, w), scherrer_size(x0, w, w_inst)
    # Scherrer applied to the exact sample width: the bias that comes from ignoring strain alone
    d_strain = scherrer_size_nm(data["true_pos"][i], data["true_fwhm_sample"][i])
    chi2_red, pval = pilot._gof(res.f, len(model.y), model.dim)
    return dict(scenario=scen, seed=seed, peak=peak, variant=variant, n_points=len(model.y),
                dim=model.dim, x0_fit=x0, x0_true=data["true_pos"][i], fwhm_fit=w,
                fwhm_true_sample=data["true_fwhm_sample"][i], fwhm_inst=w_inst, eta_fit=eta,
                D_true=d_true, D_a=d_a, D_b=d_b,
                D_a_err_pct=(d_a - d_true) / d_true * 100, D_b_err_pct=(d_b - d_true) / d_true * 100,
                D_strain_only=d_strain, D_strain_only_err_pct=(d_strain - d_true) / d_true * 100,
                dev=res.f, dev_red=chi2_red, dev_pvalue=pval, evals=res.evals,
                seconds=round(res.seconds, 2))


STUDY6_COLUMNS = ["scenario", "seed", "peak", "variant", "n_points", "dim", "x0_fit", "x0_true",
                  "fwhm_fit", "fwhm_true_sample", "fwhm_inst", "eta_fit", "D_true", "D_a", "D_b",
                  "D_a_err_pct", "D_b_err_pct", "D_strain_only", "D_strain_only_err_pct", "dev",
                  "dev_red", "dev_pvalue", "evals", "seconds"]


# ---------------------------------------------------------------- study 7: Tauc conventions
CONVENTIONS = ["T1 max-slope", "T2 fixed-range", "T3 segmented"]
STUDY3_EU = (0.03, 0.08, 0.15)


def study7_conditions():
    """(source, condition, generator kwargs, exponents to try)."""
    out = [("study3", f"Eu {int(round(eu * 1000))} meV", dict(eu=eu), (0.5,)) for eu in STUDY3_EU]
    for scen, (gen, _) in pilot.STUDY5.items():
        out.append(("study5", scen, gen, (0.5, 2.0) if scen.startswith("E4") else (0.5,)))
    return out


def fit_study7(source, condition, seed, convention, m):
    """One tangent analysis of one regenerated study-3/5 spectrum (no optimizer)."""
    from thinfit.absorption import classic_tauc, classic_urbach, tauc_fixed_range, tauc_segmented
    gen = {c: g for s, c, g, _ in study7_conditions()}[condition]
    model, truth, _ = synth.absorption_edge(seed=seed, **gen)
    E, y = model.E, model.y
    extra = {"n_points": np.nan, "n_segments": np.nan, "baseline_used": np.nan}
    if convention.startswith("T1"):
        eg = classic_tauc(E, y, m=m)  # the existing convention, unchanged
    elif convention.startswith("T2"):
        eg, extra["n_points"] = tauc_fixed_range(E, y, m=m)
    else:
        eg, info = tauc_segmented(E, y, m=m)
        extra.update(n_points=info["tauc_points"], n_segments=info["n_segments"],
                     baseline_used=info["baseline"])
    eu = classic_urbach(E, y - y.min(), eg) if np.isfinite(eg) else np.nan  # window relative to own Eg
    return dict(source=source, condition=condition, seed=seed, convention=convention, m=m,
                eg_fit=eg, eg_true=truth[0], eg_err_meV=(eg - truth[0]) * 1000, eu_fit=eu,
                eu_true=truth[1], eu_err_pct=(eu - truth[1]) / truth[1] * 100, **extra)


STUDY7_COLUMNS = ["source", "condition", "seed", "convention", "m", "eg_fit", "eg_true", "eg_err_meV",
                  "eu_fit", "eu_true", "eu_err_pct", "n_points", "n_segments", "baseline_used"]


def build_parts(seeds):
    parts = [fs._part("study6", "study6", STUDY6_BUDGET, ["scenario", "peak", "variant", "seed"],
                      STUDY6_COLUMNS + fs.TAIL,
                      [((sc, pk, var, k), "fit_study6", (sc, k, pk, var), 0.3)
                       for k in seeds for sc in pilot.STUDY4 for pk, var in STUDY6_PEAKS]),
             fs._part("study7", "study7", 0, ["source", "condition", "convention", "m", "seed"],
                      STUDY7_COLUMNS + fs.TAIL,
                      [((src, cond, conv, m, k), "fit_study7", (src, cond, k, conv, m), 0.01)
                       for k in seeds for src, cond, _, ms in study7_conditions()
                       for m in ms for conv in CONVENTIONS])]
    return parts


# ---------------------------------------------------------------- runner
def run_task(job):
    i, fn, args = job
    t0 = time.perf_counter()
    row = globals()[fn](*args)
    return i, row, time.perf_counter() - t0


def describe(p, key):
    return " | ".join(str(k) for k in key)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "full"))
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--only", default="")
    ap.add_argument("--log", default=os.path.join(ROOT, "results", "extra_studies.log"))
    ap.add_argument("--no-commit", action="store_true")
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    os.makedirs(out, exist_ok=True)
    if a.log:
        os.makedirs(os.path.dirname(os.path.abspath(a.log)), exist_ok=True)
        log = open(a.log, "a", encoding="utf-8")
        sys.stdout = fs.Tee(sys.__stdout__, log)
        sys.stderr = fs.Tee(sys.__stderr__, log)
    run_id = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    print("=" * 78)
    print(envinfo.record(out, "extra_studies.py " + " ".join(sys.argv[1:]), pilot.N_PROCS))
    print("=" * 78, flush=True)
    parts = build_parts(range(a.seeds))
    if a.only:
        wanted = [s.strip() for s in a.only.split(",") if s.strip()]
        unknown = set(wanted) - {p["name"] for p in parts}
        if unknown:
            sys.exit(f"ERROR: unknown part(s) {sorted(unknown)}")
        parts = [p for p in parts if p["name"] in wanted]
    for p in parts:
        p["path"] = os.path.join(out, f"{p['name']}.csv")
        done = fs.load_done(p["path"], p["columns"], p["keys"])
        p["todo"] = [t for t in p["tasks"] if fs._key(t[0]) not in done]
        print(f"{p['name']:8s}: {len(p['tasks']) - len(p['todo']):>5} done, {len(p['todo']):>5} to do", flush=True)
    t_start = time.perf_counter()
    with Pool(pilot.N_PROCS) as pool:
        for p in parts:
            if not p["todo"]:
                print(f"{p['name']}: already complete", flush=True)
                continue
            writer = fs.CsvAppender(p["path"], p["columns"])
            jobs = [(i, t[1], t[2]) for i, t in enumerate(p["todo"])]
            n = len(jobs)
            t_part = time.perf_counter()
            print(f"--- {p['name']} ({n} fits) started {datetime.datetime.now():%Y-%m-%d %H:%M}", flush=True)
            for j, (i, row, sec) in enumerate(pool.imap_unordered(run_task, jobs, chunksize=1), 1):
                row["objective_type"] = OBJECTIVE if p["study"] in ("study6", "study8") else ""
                row.setdefault("budget", p["budget"])
                row["run_id"] = run_id
                row["finished"] = datetime.datetime.now().isoformat(timespec="seconds")
                writer.append(row)
                el = time.perf_counter() - t_part
                if j % 25 == 0 or j == n:
                    print(f"[{datetime.datetime.now():%H:%M:%S}] {p['name']} {j:>4}/{n:<4} "
                          f"{describe(p, p['todo'][i][0]):40s} fit {sec:5.1f} s | elapsed {fs.hms(el)} | "
                          f"part ETA {fs.hms(el / j * (n - j))}", flush=True)
            print(f"--- {p['name']} complete at {datetime.datetime.now():%Y-%m-%d %H:%M}", flush=True)
            if not a.no_commit:
                fs.git_commit([p["path"], os.path.join(out, "environment.txt")],
                              f"Study {p['name'][-1]}: {p['name']} complete ({len(p['tasks'])} rows)")
    print(f"ALL DONE in {fs.hms(time.perf_counter() - t_start)}. Next: python examples/analyze_extra.py",
          flush=True)


if __name__ == "__main__":
    main()
