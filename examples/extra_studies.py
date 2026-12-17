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

from thinfit import synth, run, stream_seeds  # noqa: E402
from thinfit.profiles import caglioti_fwhm  # noqa: E402
from thinfit.metrics import scherrer_size_nm  # noqa: E402
from thinfit.scherrer import window_model, scherrer_size  # noqa: E402

OBJECTIVE = "deviance"

# ---------------------------------------------------------------- study 6: Scherrer
STUDY6_PEAKS = [("ZnO(002)", "single"), ("ZnO(101)", "single"), ("PbS(200)", "single"),
                ("PbS(400)", "single"), ("PbS(400)", "aware")]  # aware: + ZnO(103) in the window
STUDY6_BUDGET = 3000
STUDY6_HALF_WINDOW = 0.8


def fit_study6(scen, seed, peak, variant, budget=STUDY6_BUDGET, independent_streams=True,
               legacy_methods=False, details=None):
    """One reflection of one study-4 dataset, fitted alone (or with its neighbour), Scherrer size."""
    distort, _ = pilot.STUDY4[scen]
    data_seed, opt_seed = stream_seeds(seed, independent_streams)
    data = synth.distorted_pattern(seed=data_seed, **distort)
    inst = distort.get("instrument")
    labels = [peak] + (["ZnO(103)"] if variant == "aware" else [])
    idx = [data["labels"].index(lab) for lab in labels]
    windows = [data["windows"][i] for i in idx]
    i = idx[0]
    card = float(np.mean(data["windows"][i]))  # windows are card position +- 0.3 deg
    model = window_model(data["x"], data["y"], windows, card, half_window=STUDY6_HALF_WINDOW,
                         objective_type=OBJECTIVE, labels=labels)
    res = run("MS-TRF", model, budget, seed=opt_seed, legacy=legacy_methods)
    pilot.fit_details(details, res, model, budget)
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
                dev=res.f, dev_red=chi2_red, dev_pvalue=pval, evals=res.evals, evals_used=res.evals,
                seconds=round(res.seconds, 2))


STUDY6_COLUMNS = ["scenario", "seed", "peak", "variant", "n_points", "dim", "x0_fit", "x0_true",
                  "fwhm_fit", "fwhm_true_sample", "fwhm_inst", "eta_fit", "D_true", "D_a", "D_b",
                  "D_a_err_pct", "D_b_err_pct", "D_strain_only", "D_strain_only_err_pct", "dev",
                  "dev_red", "dev_pvalue", "evals", "evals_used", "seconds"]


# ---------------------------------------------------------------- study 7: Tauc conventions
CONVENTIONS = ["T1 max-slope", "T2 fixed-range", "T3 segmented"]
STUDY3_EU = (0.03, 0.08, 0.15)


def study7_conditions():
    """(source, condition, generator kwargs, exponents to try)."""
    out = [("study3", f"Eu {int(round(eu * 1000))} meV", dict(eu=eu), (0.5,)) for eu in STUDY3_EU]
    for scen, (gen, _) in pilot.STUDY5.items():
        out.append(("study5", scen, gen, (0.5, 2.0) if scen.startswith("E4") else (0.5,)))
    return out


def fit_study7(source, condition, seed, convention, m, independent_streams=True):
    """One tangent analysis of one regenerated study-3/5 spectrum (no optimizer).

    independent_streams: the data seed of studies 3/5 (child 0 of SeedSequence(seed)); False
    regenerates the original shared-stream spectra (results/full).
    """
    from thinfit.absorption import classic_tauc, classic_urbach, tauc_fixed_range, tauc_segmented
    gen = {c: g for s, c, g, _ in study7_conditions()}[condition]
    model, truth, _ = synth.absorption_edge(seed=stream_seeds(seed, independent_streams)[0], **gen)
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

# ---------------------------------------------------------------- study 8: semi-real overlap
RRUFF = os.path.join(ROOT, "data", "rruff")
# card positions (deg 2-theta, Cu Ka weighted mean) from the RRUFF DIF files
GALENA = {"111": 26.04, "200": 30.15, "220": 43.12, "311": 51.04, "222": 53.48, "400": 62.59,
          "331": 68.94, "420": 71.00, "422": 78.99, "511": 84.84}
ZINCITE = {"100": 31.76, "002": 34.42, "101": 36.24, "102": 47.51, "110": 56.54, "103": 62.81,
           "200": 66.30, "112": 67.88, "201": 69.00, "202": 76.87, "203": 89.50}
STUDY8_SEPARATIONS = (0.5, 1.0, 2.0)   # in units of the mean reference FWHM
STUDY8_METHODS = ["MS-TRF", "CMA-ES+TRF"]
STUDY8_MODELS = ["free pair", "Caglioti-constrained pair"]
STUDY8_BUDGET = 15000                  # as study 1
STUDY8_RATIO = 3.0                     # ZnO(103) : PbS(400) peak height after thinning
REF_BUDGET, REF_HALF, CAL_HALF, MIN_HEIGHT = 3000, 0.8, 0.5, 30.0
_REF = None


def study8_reference():
    """Raw patterns, reference widths and per-phase Caglioti functions (computed once per process).

    Reference fits and the width calibration use the 0.02 deg grid (pairs of 0.01 deg bins summed).
    Target reflections: +-0.8 deg window; calibration reflections: +-0.5 deg window, height > 30
    counts, the target reflection itself excluded. Single pseudo-Voigt + Ka2 + linear background,
    deviance, MS-TRF, 3000 evaluations.
    """
    global _REF
    if _REF is not None:
        return _REF
    import glob
    from thinfit.semireal import load_rruff_xy, rebin_sum, fit_caglioti
    ref = {}
    for phase, cards, target in (("galena", GALENA, "400"), ("zincite", ZINCITE, "103")):
        path = glob.glob(os.path.join(RRUFF, f"{phase.capitalize()}__*XY_RAW*.txt"))[0]
        x_raw, y_raw = load_rruff_xy(path)
        x, y = rebin_sum(x_raw, y_raw, 2)
        peaks = []
        for hkl, pos in cards.items():
            hw = REF_HALF if hkl == target else CAL_HALF
            if pos + hw > x.max():
                continue
            m = window_model(x, y, [(pos - 0.3, pos + 0.3)], pos, half_window=hw, objective_type=OBJECTIVE)
            r = run("MS-TRF", m, REF_BUDGET, seed=0)
            x0, h, w, eta = m.peak_params(r.x)[0]
            peaks.append(dict(phase=phase, hkl=hkl, card=pos, x0=x0, height=h, fwhm=w, eta=eta,
                              dev_red=m.reduced_chi2(r.x), n_points=len(m.y), target=hkl == target))
        cal = [p for p in peaks if not p["target"] and p["height"] > MIN_HEIGHT]
        uvw = fit_caglioti([p["x0"] for p in cal], [p["fwhm"] for p in cal])
        tgt = [p for p in peaks if p["target"]][0]
        ref[phase] = dict(x_raw=x_raw, y_raw=y_raw, peaks=peaks, caglioti=uvw, target=tgt,
                          n_cal=len(cal), fwhm_pred=float(caglioti_fwhm(tgt["x0"], *uvw)))
    ref["mean_fwhm"] = 0.5 * (ref["galena"]["target"]["fwhm"] + ref["zincite"]["target"]["fwhm"])
    hg, hz = ref["galena"]["target"]["height"], ref["zincite"]["target"]["height"]
    # thin the pattern whose target peak is too strong for the 1:3 (PbS:ZnO) ratio
    ref["thin"] = ("zincite", STUDY8_RATIO * hg / hz) if hz > STUDY8_RATIO * hg else ("galena", hz / (STUDY8_RATIO * hg))
    _REF = ref
    return ref


def study8_data(sep_factor, rep, data_seed=None, raw=None):
    """Semi-real overlap: galena shifted by whole 0.01 deg steps, one pattern thinned, counts added,
    then rebinned to 0.02 deg. Returns x, y (window +-2 deg around the pair), true positions, info.

    raw: optional (galena counts, zincite counts) on the raw grid, replacing the RRUFF counts
    (used by the step 6 study to draw new measurements of the two reference patterns)."""
    from thinfit.semireal import shift_counts, binomial_thin, rebin_sum
    ref = study8_reference()
    g, z = ref["galena"], ref["zincite"]
    assert np.allclose(g["x_raw"], z["x_raw"])
    yg_raw, yz_raw = (g["y_raw"], z["y_raw"]) if raw is None else raw
    sep = sep_factor * ref["mean_fwhm"]
    steps = int(round(((z["target"]["x0"] - sep) - g["target"]["x0"]) / 0.01))
    xs, yg = shift_counts(g["x_raw"], yg_raw, steps)
    yz = yz_raw[np.isin(np.round(z["x_raw"], 4), np.round(xs, 4))]
    rng = np.random.default_rng(rep if data_seed is None else data_seed)
    which, p = ref["thin"]
    if which == "zincite":
        yz = binomial_thin(yz, p, rng)
    else:
        yg = binomial_thin(yg, p, rng)
    x, y = rebin_sum(xs, yg + yz, 2)
    pos_g = g["target"]["x0"] + steps * 0.01
    pos_z = z["target"]["x0"]
    center = 0.5 * (pos_g + pos_z)
    sel = np.abs(x - center) <= 2.0
    return x[sel], y[sel], (pos_g, pos_z), dict(steps=steps, sep_deg=pos_z - pos_g, thin=which, p=p)


def fit_study8(sep_factor, rep, model_type, method, budget=STUDY8_BUDGET, independent_streams=True,
               legacy_methods=False, details=None, raw=None, seeds=None):
    """One Study 8 fit. raw (counts replacing the RRUFF patterns) and seeds ((data seed, optimizer
    seed) replacing stream_seeds(rep)) are only used by the step 6 study; defaults keep Study 8."""
    from thinfit.xrd import XRDModel
    from thinfit.semireal import CagliotiPairModel
    ref = study8_reference()
    data_seed, opt_seed = stream_seeds(rep, independent_streams) if seeds is None else seeds
    x, y, (pg, pz), info = study8_data(sep_factor, rep, data_seed, raw=raw)
    windows = [(pg - 0.3, pg + 0.3), (pz - 0.3, pz + 0.3)]
    labels = ["PbS(400)", "ZnO(103)"]
    if model_type == "free pair":
        model = XRDModel(x, y, windows, width_model="free", bg_order=2, objective_type=OBJECTIVE, labels=labels)
    else:
        model = CagliotiPairModel(x, y, windows, bg_order=2, objective_type=OBJECTIVE, labels=labels,
                                  caglioti=[ref["galena"]["caglioti"], ref["zincite"]["caglioti"]])
    res = run(method, model, budget, seed=opt_seed, legacy=legacy_methods)
    pilot.fit_details(details, res, model, budget)
    pk = model.peak_params(res.x)
    # match fitted peaks to the truth in 2-theta order, as study 1 does (metrics.xrd_recovery):
    # PbS(400) is the low-angle peak; a swap of the two labels is recorded, not counted as an error
    swapped = bool(pk[0, 0] > pk[1, 0])
    if swapped:
        pk = pk[::-1]
    wg, wz = ref["galena"]["target"]["fwhm"], ref["zincite"]["target"]["fwhm"]
    err_g, err_z = (pk[0, 2] - wg) / wg, (pk[1, 2] - wz) / wz
    perr_g, perr_z = abs(pk[0, 0] - pg), abs(pk[1, 0] - pz)
    dev_red, pval = pilot._gof(res.f, len(model.y), model.dim)
    return dict(sep_factor=sep_factor, sep_deg=info["sep_deg"], shift_steps=info["steps"], rep=rep,
                model=model_type, method=method, n_points=len(model.y), dim=model.dim, dev=res.f,
                dev_red=dev_red, dev_pvalue=pval,
                PbS_fwhm_fit=pk[0, 2], PbS_fwhm_ref=wg, PbS_fwhm_err_pct=err_g * 100,
                ZnO_fwhm_fit=pk[1, 2], ZnO_fwhm_ref=wz, ZnO_fwhm_err_pct=err_z * 100,
                PbS_pos_err_deg=perr_g, ZnO_pos_err_deg=perr_z, PbS_eta=pk[0, 3], ZnO_eta=pk[1, 3],
                recovered=bool(abs(err_g) < 0.05 and abs(err_z) < 0.05 and perr_g < 0.02 and perr_z < 0.02),
                labels_swapped=swapped, thinned=info["thin"], thin_p=info["p"], evals=res.evals, evals_used=res.evals,
                seconds=round(res.seconds, 2))


STUDY8_COLUMNS = ["sep_factor", "sep_deg", "shift_steps", "rep", "model", "method", "n_points", "dim", "dev",
                  "dev_red", "dev_pvalue", "PbS_fwhm_fit", "PbS_fwhm_ref", "PbS_fwhm_err_pct", "ZnO_fwhm_fit",
                  "ZnO_fwhm_ref", "ZnO_fwhm_err_pct", "PbS_pos_err_deg", "ZnO_pos_err_deg", "PbS_eta",
                  "ZnO_eta", "recovered", "labels_swapped", "thinned", "thin_p", "evals", "evals_used",
                  "seconds"]


def build_parts(seeds):
    parts = [fs._part("study6", "study6", STUDY6_BUDGET, ["scenario", "peak", "variant", "seed"],
                      STUDY6_COLUMNS + fs.TAIL,
                      [((sc, pk, var, k), "fit_study6", (sc, k, pk, var, STUDY6_BUDGET, False, True), 0.3)
                       for k in seeds for sc in pilot.STUDY4 for pk, var in STUDY6_PEAKS]),
             fs._part("study7", "study7", 0, ["source", "condition", "convention", "m", "seed"],
                      STUDY7_COLUMNS + fs.TAIL,
                      [((src, cond, conv, m, k), "fit_study7", (src, cond, k, conv, m, False), 0.01)
                       for k in seeds for src, cond, _, ms in study7_conditions()
                       for m in ms for conv in CONVENTIONS]),
             fs._part("study8", "study8", STUDY8_BUDGET, ["sep_factor", "model", "method", "rep"],
                      STUDY8_COLUMNS + fs.TAIL,
                      [((s, mod, meth, k), "fit_study8", (s, k, mod, meth, STUDY8_BUDGET, False, True), 3.0)
                       for k in seeds for s in STUDY8_SEPARATIONS for mod in STUDY8_MODELS
                       for meth in STUDY8_METHODS])]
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
