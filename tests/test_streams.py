"""Independent random streams, per-fit details and evals_used (JAP revision, step 2)."""
import csv
import gzip
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "examples"))
import pilot  # noqa: E402
import details_io  # noqa: E402
from thinfit import synth, stream_seeds  # noqa: E402

FULL_STUDY1 = os.path.join(ROOT, "results", "full", "study1.csv")


@pytest.mark.skipif(not os.path.exists(FULL_STUDY1), reason="results/full/study1.csv not present")
@pytest.mark.parametrize("method", pilot.XRD_METHODS)
def test_legacy_streams_reproduce_full_study1_seed0(method):
    """Shared stream + legacy methods reproduce the stored study-1 row (1 FWHM, seed 0) exactly."""
    with open(FULL_STUDY1, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh)
                if r["seed"] == "0" and r["separation_fwhm"] == "1.0" and r["method"] == method]
    assert len(rows) == 1
    old = rows[0]
    new = pilot.fit_study1(1.0, 0, method, 15000, "deviance", independent_streams=False, legacy_methods=True)
    for col in ("chi2", "chi2_true", "chi2_red", "max_fwhm_rel_err", "max_pos_err_deg",
                "PbS(400)_fwhm_rel_err", "ZnO(103)_fwhm_rel_err"):
        assert new[col] == float(old[col]), col  # exact, not approximate
    assert new["evals"] == int(old["evals"]) == new["evals_used"]
    assert str(new["recovered"]) == old["recovered"]


def test_stream_seeds():
    d, o = stream_seeds(3, independent_streams=False)
    assert d == o == 3
    d, o = stream_seeds(3, independent_streams=True)
    a, b = np.random.default_rng(d).random(5), np.random.default_rng(o).random(5)
    assert not np.allclose(a, b)
    # deterministic: the same k gives the same children
    d2, o2 = stream_seeds(3)
    assert np.allclose(np.random.default_rng(d2).random(5), a)
    assert np.allclose(np.random.default_rng(o2).random(5), b)


def test_independent_streams_decouple_data_and_first_start():
    """Legacy: the first optimizer draws equal the data's position-jitter draws; independent: not."""
    dl, ol = stream_seeds(5, independent_streams=False)
    jitter = np.random.default_rng(dl).uniform(-0.08, 0.08, 14)
    first_start = np.random.default_rng(ol).random(37)[:14]
    assert np.allclose(jitter, -0.08 + 0.16 * first_start)
    di, oi = stream_seeds(5, independent_streams=True)
    jitter = np.random.default_rng(di).uniform(-0.08, 0.08, 14)
    first_start = np.random.default_rng(oi).random(37)[:14]
    assert not np.allclose(jitter, -0.08 + 0.16 * first_start)


def test_independent_streams_change_data_but_keep_the_generator():
    a = synth.overlap_pair(seed=stream_seeds(0)[0])[0].y
    b = synth.overlap_pair(seed=0)[0].y
    c = synth.overlap_pair(seed=stream_seeds(0)[0])[0].y
    assert np.array_equal(a, c) and not np.array_equal(a, b)


@pytest.mark.parametrize("method", ["MS-TRF", "CMA-ES", "CMA-ES+TRF", "DE"])
def test_details_record(method):
    details = {}
    row = pilot.fit_study1(1.0, 2, method, 3000, "deviance", details=details)
    model = synth.overlap_pair(separation_fwhm=1.0, seed=stream_seeds(2)[0], objective_type="deviance")[0]
    assert len(details["x"]) == model.dim == len(details["x_names"])
    assert details["x_names"][:4] == ["PbS(400):x0", "PbS(400):height", "PbS(400):fwhm", "PbS(400):eta"]
    assert np.all(np.asarray(details["x"]) >= model.lower - 1e-12)
    assert np.all(np.asarray(details["x"]) <= model.upper + 1e-12)
    h = np.asarray(details["history"])
    assert np.all(np.diff(h[:, 0]) > 0) and np.all(np.diff(h[:, 1]) < 0)  # strictly improving
    assert h[-1, 1] == pytest.approx(details["best_f"]) == pytest.approx(row["chi2"])
    assert details["evals_used"] == row["evals_used"] == row["evals"] <= 3000
    if method == "MS-TRF":
        assert details["ms_trf_restarts"] >= 1 and details["trf_runs"] == details["ms_trf_restarts"]
    if method.startswith("CMA-ES"):
        p = details["cma_popsizes"]
        assert details["cma_restarts"] == len(p) >= 1
        assert all(b == 2 * a for a, b in zip(p[:-1], p[1:]))  # IPOP doubling
    if method == "CMA-ES+TRF":  # one TRF from the CMA-ES best, then TRF restarts until the budget is spent
        assert details["trf_runs"] == 1 + details["ms_trf_restarts"] and details["evals_used"] == 3000
    if method == "DE":
        assert details["ms_trf_restarts"] == 0 and details["cma_restarts"] == 0


def test_legacy_hybrid_reports_evals_used_below_budget():
    row = pilot.fit_study1(1.0, 0, "CMA-ES+TRF", 15000, "deviance", independent_streams=False,
                           legacy_methods=True)
    assert row["evals_used"] == row["evals"] < 15000  # stops when its single TRF run converges


def test_details_file_survives_a_torn_last_record(tmp_path):
    path = str(tmp_path / "d.jsonl.gz")
    for k in range(3):
        details_io.append_record(path, {"seed": k, "x": [k, k + 0.5]})
    recs, clean = details_io.load_details(path)
    assert clean and [r["seed"] for r in recs] == [0, 1, 2]
    with open(path, "ab") as fh:  # a fourth member cut off mid-write
        fh.write(gzip.compress(b'{"seed": 3, "x": [3]}\n')[:-6])
    recs, clean = details_io.load_details(path)
    assert not clean and [r["seed"] for r in recs] == [0, 1, 2]
    assert details_io.repair_details(path) == 3
    recs, clean = details_io.load_details(path)
    assert clean and len(recs) == 3
    details_io.append_record(path, {"seed": 1, "x": [9]})  # a re-run after a crash: last wins
    assert details_io.latest_by_key(details_io.load_details(path)[0], ["seed"])[("1",)]["x"] == [9]
