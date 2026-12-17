"""Hyperparameter-sensitivity study (JAP revision step 5): L-SHADE, BIPOP-CMA-ES, PSO options,
the configuration grid and the selection rule."""
import csv
import os
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "examples"))
import hp_runs  # noqa: E402
import pilot  # noqa: E402
from thinfit import run, stream_seeds  # noqa: E402
from thinfit import optimizers as opt  # noqa: E402


class Sphere:
    """Minimal model: shifted sphere on [-5, 5]^dim (objective only)."""

    def __init__(self, dim=5, shift=1.3):
        self.dim, self.lower, self.upper = dim, -5.0 * np.ones(dim), 5.0 * np.ones(dim)
        self.c = shift * np.ones(dim)

    def objective(self, x):
        return float(np.sum((x - self.c) ** 2))


# ------------------------------------------------------------------ L-SHADE components
def test_weighted_lehmer_mean():
    S, w = [0.2, 0.6], [0.25, 0.75]
    assert opt._weighted_lehmer_mean(S, w) == pytest.approx((0.25 * 0.04 + 0.75 * 0.36) / (0.25 * 0.2 + 0.75 * 0.6))
    assert opt._weighted_lehmer_mean([0.5, 0.5, 0.5], [0.2, 0.3, 0.5]) == pytest.approx(0.5)


def test_lshade_population_schedule():
    assert opt._lshade_pop_size(0, 10000, 180, 4) == 180
    assert opt._lshade_pop_size(10000, 10000, 180, 4) == 4
    assert opt._lshade_pop_size(5000, 10000, 180, 4) == 92
    sizes = [opt._lshade_pop_size(n, 10000, 180, 4) for n in range(0, 10001, 500)]
    assert sizes == sorted(sizes, reverse=True)


def test_lshade_bound_handling_is_midpoint_to_parent():
    v = np.array([-0.4, 0.5, 1.6])
    x = np.array([0.2, 0.3, 0.8])
    assert np.allclose(opt._lshade_bound(v, x), [0.1, 0.5, 0.9])


def test_lshade_defaults_are_the_published_ones():
    import inspect
    sig = inspect.signature(opt._lshade).parameters
    got = {k: sig[k].default for k in opt.LSHADE_DEFAULTS}
    assert got == dict(r_ninit=18.0, n_min=4, r_arc=2.6, p_best=0.11, H=6)


def test_lshade_solves_sphere_uses_budget_and_is_reproducible():
    r1 = run("L-SHADE", Sphere(), 6000, seed=3)
    r2 = run("L-SHADE", Sphere(), 6000, seed=3)
    assert r1.evals == 6000
    assert r1.f < 1e-8
    assert r1.f == r2.f and np.array_equal(r1.x, r2.x)


def test_lshade_single_memory_slot_runs():
    """H = 1 overwrites the only memory slot every generation (incl. the terminal CR value)."""
    r = run("L-SHADE", Sphere(dim=3), 800, seed=1, H=1)
    assert r.evals == 800


# ------------------------------------------------------------------ BIPOP, PSO, CMA-ES options
def test_bipop_uses_the_whole_budget_and_restarts():
    r = run("BIPOP-CMA-ES", Sphere(dim=4), 20000, seed=5, sigma0=0.2)
    assert r.evals == 20000
    assert r.f < 1e-10
    assert len(r.info["cma_popsizes"]) > 1  # restarted (small and/or large populations)
    assert not os.path.exists("outcmaes")


def test_bipop_reproducible():
    a = run("BIPOP-CMA-ES", Sphere(dim=4), 5000, seed=9)
    b = run("BIPOP-CMA-ES", Sphere(dim=4), 5000, seed=9)
    assert a.f == b.f and a.info["cma_popsizes"] == b.info["cma_popsizes"]


def test_pso_linear_inertia_and_no_clamp_run():
    r = run("PSO", Sphere(), 4000, seed=2, swarm=20, w=0.9, w_end=0.4, c1=2.0, c2=2.0, vmax=None)
    assert r.evals == 4000 and np.isfinite(r.f)


def test_cma_popsize_multiplier():
    cfg = hp_runs.CONFIGS["CMA-ES_sig0.3_pop4x"]
    assert hp_runs.method_kwargs(cfg, 37)["popsize"] == 4 * (4 + int(3 * np.log(37)))
    assert "popsize" not in hp_runs.method_kwargs(hp_runs.CONFIGS["CMA-ES_sig0.3_pop1x"], 37)
    r = run("CMA-ES", Sphere(), 3000, seed=0, **hp_runs.method_kwargs(cfg, 5))
    assert r.info["cma_popsizes"][0] == 4 * (4 + int(3 * np.log(5)))


# ------------------------------------------------------------------ grid
def test_grid_sizes_and_defaults():
    by_family = {}
    for c in hp_runs.CONFIGS.values():
        by_family.setdefault(c["family"], []).append(c)
    assert len(by_family["DE"]) == 13 and len(by_family["PSO"]) == 12
    assert len(by_family["GWO"]) == 3 and len(by_family["CMA-ES"]) == 10
    defaults = {c["id"] for c in hp_runs.CONFIGS.values() if c["default"] and c["family"] != "reference"}
    assert defaults == {"DE_p100_F0.5_CR0.9", "PSO_s40_const_v0.2", "GWO_n30", "CMA-ES_sig0.3_pop1x"}


REVISION_STUDY1 = os.path.join(ROOT, "results", "revision", "study1.csv")


@pytest.mark.skipif(not os.path.exists(REVISION_STUDY1), reason="results/revision not present")
@pytest.mark.parametrize("cid,method", [("DE_p100_F0.5_CR0.9", "DE"), ("PSO_s40_const_v0.2", "PSO"),
                                        ("GWO_n30", "GWO"), ("CMA-ES_sig0.3_pop1x", "CMA-ES")])
def test_default_configs_reproduce_the_revision_run(cid, method):
    """The default configuration of each family reproduces the results/revision Study 1 row exactly."""
    with open(REVISION_STUDY1, newline="", encoding="utf-8") as fh:
        old = [r for r in csv.DictReader(fh)
               if r["seed"] == "3" and r["separation_fwhm"] == "1.0" and r["method"] == method][0]
    new = hp_runs.fit_hp("s1_1.0_15k", cid, 3, 15000)
    assert new["chi2"] == float(old["chi2"])
    assert new["max_fwhm_rel_err"] == float(old["max_fwhm_rel_err"])


def test_selection_rule():
    rows = []
    for ds in hp_runs.TUNE_DATASETS:
        for k in range(1000, 1004):
            for cid in hp_runs.CONFIGS:
                chi2 = 100.0 + (0 if cid in ("MS-TRF", "DE_p20_F0.8_CR0.9") else 50.0)
                if cid == "DE_p50_F0.8_CR0.9":
                    chi2 = 100.5 if k < 1002 else 120.0  # reached 2 per dataset
                if cid == "DE_p50_F0.5_CR0.9":
                    chi2 = 100.5 if k < 1002 else 110.0  # reached 2, smaller median delta
                rows.append(dict(dataset=ds, config=cid, seed=k, chi2=chi2))
    s, best = hp_runs.tuning_summary(pd.DataFrame(rows))
    assert best["DE"] == "DE_p20_F0.8_CR0.9"
    de = s[s.family == "DE"].config.tolist()
    assert de[:3] == ["DE_p20_F0.8_CR0.9", "DE_p50_F0.5_CR0.9", "DE_p50_F0.8_CR0.9"]
    assert int(s[s.config == "DE_p50_F0.5_CR0.9"].reached_total.iloc[0]) == 4


def test_fill_report_replaces_only_marked_blocks(tmp_path):
    import analyze_hp
    p = tmp_path / "r.md"
    p.write_text("intro\n<!-- BEGIN t -->\nold\n<!-- END t -->\nprose\n", encoding="utf-8")
    for _ in range(2):  # idempotent
        analyze_hp.fill_report(str(p), {"t": "| a |", "missing": "x"})
    assert p.read_text(encoding="utf-8") == "intro\n<!-- BEGIN t -->\n| a |\n<!-- END t -->\nprose\n"
    assert analyze_hp._d(5e-12) == "<0.001" and analyze_hp._d(123456.0) == "1.23e5"


def test_add_best_known_with_extra_fits():
    import analyze_full as af
    d = pd.DataFrame(dict(separation_fwhm=[0.5, 0.5, 1.0], seed=[2, 2, 2], chi2=[184.3, 185.4, 170.0]))
    extra = pd.DataFrame(dict(separation_fwhm=[0.5], seed=[2], chi2_extra=[183.05]))
    out = af.add_best_known(d, ["separation_fwhm", "seed"], extra)
    assert np.allclose(out.delta_chi2, [1.25, 2.35, 0.0])
    assert out.reached_min.tolist() == [False, False, True]
    same = af.add_best_known(d, ["separation_fwhm", "seed"])
    assert np.allclose(same.delta_chi2, [0.0, 1.1, 0.0])
