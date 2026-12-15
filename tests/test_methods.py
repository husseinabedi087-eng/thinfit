"""Method fixes for the JAP revision: budget-filling hybrid and per-restart CMA-ES seeds.

legacy=True (run) / legacy_methods=True (fit functions) keeps the original behaviour so that
results/full and results/revision/streams_only can be reproduced exactly.
"""
import csv
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "examples"))
import pilot  # noqa: E402
from thinfit import synth, run, stream_seeds  # noqa: E402

STREAMS_ONLY_STUDY1 = os.path.join(ROOT, "results", "revision", "streams_only", "study1.csv")


@pytest.mark.skipif(not os.path.exists(STREAMS_ONLY_STUDY1), reason="streams_only results not present")
@pytest.mark.parametrize("method", pilot.XRD_METHODS)
def test_legacy_methods_reproduce_streams_only_run(method):
    """Independent streams + legacy methods reproduce the earlier streams-only study-1 row exactly."""
    with open(STREAMS_ONLY_STUDY1, newline="", encoding="utf-8") as fh:
        old = [r for r in csv.DictReader(fh)
               if r["seed"] == "0" and r["separation_fwhm"] == "1.0" and r["method"] == method][0]
    new = pilot.fit_study1(1.0, 0, method, 15000, "deviance", independent_streams=True, legacy_methods=True)
    for col in ("chi2", "max_fwhm_rel_err", "PbS(400)_fwhm_rel_err", "ZnO(103)_fwhm_rel_err"):
        assert new[col] == float(old[col]), col
    assert new["evals_used"] == int(old["evals_used"])


@pytest.mark.parametrize("method", ["CMA-ES+TRF", "DE+TRF", "PSO+TRF"])
@pytest.mark.parametrize("maker,budget", [(lambda s: synth.overlap_pair(seed=s)[0], 6000),
                                          (lambda s: synth.full_pattern(width_model="wh", seed=s)[0], 4000)])
def test_new_hybrid_uses_exactly_the_budget(method, maker, budget):
    model = maker(stream_seeds(1)[0])
    new = run(method, model, budget, seed=stream_seeds(1)[1])
    assert new.evals == budget
    # extra TRF restarts happen only if the first TRF run converges before the budget is gone
    # (on the 37-parameter WH model at this small budget the first run itself uses it all)
    assert new.info["trf_runs"] == 1 + new.info["ms_trf_restarts"]


def test_legacy_hybrid_stops_after_one_trf():
    model = synth.overlap_pair(seed=stream_seeds(1)[0])[0]
    old = run("CMA-ES+TRF", model, 15000, seed=stream_seeds(1)[1], legacy=True)
    assert old.evals < 15000 and old.info["trf_runs"] == 1 and old.info["ms_trf_restarts"] == 0


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_budget_filling_never_worsens_the_hybrid(seed):
    """With a global phase that the flag does not change (DE), the extra restarts can only improve."""
    model = synth.overlap_pair(seed=stream_seeds(seed)[0])[0]
    old = run("DE+TRF", model, 6000, seed=stream_seeds(seed)[1], legacy=True)
    new = run("DE+TRF", model, 6000, seed=stream_seeds(seed)[1], legacy=False)
    assert new.f <= old.f and new.evals == 6000 >= old.evals


def test_cma_restart_seeds_differ_and_legacy_reuses_one():
    model = synth.overlap_pair(seed=stream_seeds(4)[0])[0]
    new = run("CMA-ES", model, 30000, seed=stream_seeds(4)[1])
    old = run("CMA-ES", model, 30000, seed=stream_seeds(4)[1], legacy=True)
    s_new, s_old = new.info["cma_seeds"], old.info["cma_seeds"]
    assert len(s_new) >= 2 and len(set(s_new)) == len(s_new)  # a fresh pycma seed per restart
    assert len(s_old) >= 2 and len(set(s_old)) == 1  # legacy: the first seed for every restart
    assert s_new[0] == s_old[0]  # the first draw is unchanged
    assert new.info["cma_popsizes"][0] == old.info["cma_popsizes"][0]
    assert all(b == 2 * a for a, b in zip(new.info["cma_popsizes"][:-1], new.info["cma_popsizes"][1:]))


def test_hybrid_records_cma_seeds_per_restart():
    details = {}
    pilot.fit_study1(1.0, 4, "CMA-ES+TRF", 30000, "deviance", details=details)
    assert details["cma_restarts"] == len(details["cma_seeds"]) == len(details["cma_popsizes"]) >= 1
    assert len(set(details["cma_seeds"])) == len(details["cma_seeds"])
    assert details["evals_used"] == 30000


@pytest.mark.parametrize("method", ["MS-TRF", "DE", "PSO", "GWO"])
def test_legacy_flag_does_not_touch_other_methods(method):
    model = synth.overlap_pair(seed=stream_seeds(2)[0])[0]
    a = run(method, model, 3000, seed=stream_seeds(2)[1], legacy=True)
    b = run(method, model, 3000, seed=stream_seeds(2)[1], legacy=False)
    assert a.f == b.f and a.evals == b.evals == 3000
