"""Monte Carlo misfit thresholds: objective per dof at the TRUE parameters on clean data.

Study 4: clean S0 patterns (Poisson noise), naive WH model, objective_type as in the study.
Study 5: clean E0 edges (Gaussian noise, known sigma), one threshold per model dimension.
Seeds start at 100000, disjoint from the study seeds (0-29) and the pilot seeds.
The 99th percentile is the flag threshold. Writes <out>/thresholds.json.

Usage:  python examples/calibrate_threshold.py [--n 2000] [--objective deviance] [--out results/full]
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pilot  # noqa: E402  (BLAS threads)
import numpy as np  # noqa: E402
from multiprocessing import Pool  # noqa: E402
from scipy.stats import chi2 as chi2_dist  # noqa: E402
from thinfit import synth  # noqa: E402

SEED0 = 100000


def xrd_value(args):
    seed, objective = args
    data = synth.distorted_pattern(seed=seed)
    model = synth.pattern_model(data, objective_type=objective)
    truth = synth.pattern_truth(data, model)
    return model.objective(truth) / (len(model.y) - model.dim), len(model.y), model.dim


def edge_value(seed):
    """chi2/dof at the truth on a clean E0 edge, for each study-5 model dimension (4, 5, 7)."""
    model, truth, _ = synth.absorption_edge(seed=seed)
    c = model.objective(truth)  # base parameters; the extra terms are zero at the truth
    n = len(model.y)
    return {dim: c / (n - dim) for dim in (4, 5, 7)}, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=2000)
    ap.add_argument("--objective", default="deviance", choices=["neyman", "deviance"])
    ap.add_argument("--out", default=os.path.join(os.path.dirname(HERE), "results", "full"))
    a = ap.parse_args()
    seeds = range(SEED0, SEED0 + a.n)
    with Pool(pilot.N_PROCS) as pool:
        xr = pool.map(xrd_value, [(s, a.objective) for s in seeds], chunksize=20)
        ed = pool.map(edge_value, seeds, chunksize=50)
    v = np.array([r[0] for r in xr])
    n_x, dim_x = xr[0][1], xr[0][2]
    out = {"n_patterns": a.n, "seeds": [SEED0, SEED0 + a.n - 1], "percentile": 99,
           "study4": {"objective": a.objective, "n_points": n_x, "dim": dim_x,
                      "threshold": float(np.percentile(v, 99)), "mean": float(v.mean()),
                      "sd": float(v.std(ddof=1)), "p50": float(np.median(v)),
                      "p95": float(np.percentile(v, 95))},
           "study5": {}}
    n_e = ed[0][1]
    for dim in (4, 5, 7):
        e = np.array([r[0][dim] for r in ed])
        out["study5"][str(dim)] = {"n_points": n_e, "dim": dim,
                                   "threshold": float(np.percentile(e, 99)), "mean": float(e.mean()),
                                   "analytic_99": float(chi2_dist.ppf(0.99, n_e) / (n_e - dim))}
    os.makedirs(a.out, exist_ok=True)
    path = os.path.join(a.out, "thresholds.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))
    print("wrote", path)


if __name__ == "__main__":
    main()
