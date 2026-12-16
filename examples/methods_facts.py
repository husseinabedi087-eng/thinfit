"""Facts for the Methods section from the per-fit side files of the revision run.

Per part and method: number of fits, budget use (evals_used == budget), MS-TRF restarts
(for hybrids: TRF restarts after the first TRF run), CMA-ES (re)starts and population sizes.
Writes results/revision/analysis/methods_facts.csv and prints it.
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import details_io  # noqa: E402

PARTS = ["study1", "study2_10k", "study2_30k", "study2_60k", "study3", "study4", "study5", "study6", "study8"]


def q(v):
    v = np.asarray(v, float)
    if not len(v):
        return ""
    return f"{np.median(v):g} [{np.min(v):g}-{np.max(v):g}]"


def main(src=os.path.join(ROOT, "results", "revision")):
    rows = []
    for part in PARTS:
        recs, clean = details_io.load_details(os.path.join(src, f"{part}_details.jsonl.gz"))
        df = pd.DataFrame(recs)
        if "method" not in df:  # studies 5 and 6 store the fit type, all MS-TRF
            df["method"] = "MS-TRF"
        df = df[df.get("evals_used", pd.Series(0, index=df.index)).fillna(0) > 0]
        for m, g in df.groupby("method"):
            pops = [p for lst in g.get("cma_popsizes", pd.Series([[]] * len(g))) if isinstance(lst, list) for p in lst]
            rows.append(dict(
                part=part, method=m, fits=len(g), budget=int(g.budget.iloc[0]),
                exact_budget=f"{int((g.evals_used == g.budget).sum())}/{len(g)}",
                ms_trf_restarts=q(g.ms_trf_restarts) if "ms_trf_restarts" in g else "",
                trf_runs=q(g.trf_runs) if "trf_runs" in g else "",
                cma_starts=q(g.cma_restarts) if "CMA" in m and "cma_restarts" in g else "",
                cma_popsizes=(", ".join(f"{p}: {c}" for p, c in sorted(pd.Series(pops).value_counts().items()))
                              if "CMA" in m else ""),
                fits_with_cma_restart=(f"{int((g.cma_restarts > 1).sum())}/{len(g)}" if "CMA" in m else ""),
                side_file_clean=clean))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(src, "analysis", "methods_facts.csv"), index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 80)
    print(t.to_string(index=False))


if __name__ == "__main__":
    main()
