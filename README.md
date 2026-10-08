# thinfit — physics-constrained metaheuristic fitting for thin-film characterization

Research code for the paper idea *“Initialization-free metaheuristic parameter
extraction for thin-film characterization: overlapping XRD peak deconvolution and
joint Tauc–Urbach absorption-edge fitting.”*

Every analysis is posed as a bounded optimization problem on a full physical
model, so no linear region has to be picked by hand and no initial guess is needed.

## Layout

```
thinfit/
  profiles.py     pseudo-Voigt, Cu Kα1/Kα2 doublet, Chebyshev background
  xrd.py          P1: multi-peak XRD model, three width models (free / shared_eta / wh)
  absorption.py   P2: joint Tauc–Urbach edge model + conventional tangent baselines
  synth.py        synthetic data with known ground truth (PbS/ZnO reference cards)
  optimizers.py   MS-TRF, DE, PSO, GWO, CMA-ES, hybrids; identical evaluation budget
  metrics.py      Δχ² to best-known minimum, parameter recovery, Scherrer size
  scherrer.py     single-window peak model + Scherrer size (study 6)
  semireal.py     measured-pattern overlaps: rebin, shift, thinning, Caglioti widths (study 8)
tests/            unit tests (pytest)
data/rruff/       RRUFF raw powder profiles (zincite R050419, galena R070325) + README
examples/
  pilot.py        the five pilot studies -> results/*.csv
  figures.py      pilot figures -> figures/*.png
  summary.py      median [IQR] tables for studies 4 and 5
  envinfo.py      run environment -> environment.txt
  full_study.py   full study, crash-safe and resumable -> results/full/*.csv
  calibrate_threshold.py  Monte Carlo misfit thresholds -> results/full/thresholds.json
  analyze_full.py statistics, figures and README section for the full study
  extra_studies.py   studies 6-8, crash-safe and resumable -> results/full/study6-8.csv
  analyze_extra.py   tables, tests and fig8-fig10 for studies 6-8
  rruff_fetch.py     fetch single members of the RRUFF bulk archives (HTTP range requests)
run_full_study.ps1  launcher for the full study (Windows PowerShell)
```

## Running

```bash
pip install numpy scipy matplotlib pandas cma pytest
python -m pytest -q
python examples/pilot.py study1 10          # overlapping pair, 10 seeds
python examples/pilot.py study2 4 30000     # whole pattern, 4 seeds, 30k evaluations
python examples/pilot.py study3 10          # absorption edge
python examples/pilot.py study4 6 30000     # XRD misspecification, 6 seeds
python examples/pilot.py study5 10 8000     # edge misspecification, 10 seeds
python examples/figures.py                  # --new: only fig5/fig6
python examples/summary.py
```

`pilot.py` runs one worker per physical core (`os.cpu_count() // 2`, override with
`THINFIT_PROCS`) and pins OpenBLAS/OpenMP/MKL to one thread per worker; without that,
12 workers × ~23 BLAS threads oversubscribed a 6-core machine. Results are unaffected
(checked: identical χ² with 1 or default BLAS threads). Every run appends its
environment (git commit, Python, CPU, thread settings, `pip freeze`) to
`results/environment.txt`.

## The models

**XRD (P1).** Sum of pseudo-Voigt peaks, each with its Kα2 twin tied to the Kα1
position by Bragg's law (intensity ratio 0.5), on a Chebyshev background, with
Poisson-weighted χ² as the objective. Peak positions are bounded to reference-card
windows (±0.3°). The objective is chosen with `objective_type`:

* `"neyman"` (default): χ² with σ² = max(y, 1). It is biased upward at low counts
  (per data point about +2.5 % at the true parameters on these patterns).
* `"deviance"`: Poisson deviance 2 Σ (m − y + y ln(y/m)), with signed residuals
  sign(m − y)·√dᵢ for least squares. At the true parameters it averages 1.006 per
  data point over 100 generated patterns.

(The name `objective_type` avoids a clash with the `objective(p)` method.) Width models:

| model | widths | parameters per phase | dimension (14-peak ZnO+PbS) |
|---|---|---|---|
| `free` | one FWHM and η per peak | — | 59 |
| `shared_eta` | one FWHM per peak, η per phase | η | 47 |
| `wh` | Williamson–Hall inside the fit: β cosθ = Kλ/D + 4ε sinθ | D, ε, η | 37 |

**Absorption edge (P2).** Tauc law above a junction energy E_t and an Urbach tail
below it; E_t follows in closed form from continuity of α and d(ln α)/dE, so the
four parameters [Eg, Eu, C, offset] are fitted to the whole edge at once.

## Fairness rules built into the benchmark

* All methods search the same unit hypercube mapped to the same physical bounds.
* Every objective **or residual** call counts toward the budget, including the
  finite-difference calls of the least-squares solver.
* Two separate success measures:
  *reached minimum* (Δχ² ≤ 1 against the best value any method found on that dataset)
  tests the optimizer; *recovered* (all FWHM within 5 %, positions within 0.02°)
  tests whether the data and model contain enough information.

## Pilot findings (small seed counts — indicative only)

Budgets: 15 000 evaluations (pair, 11-D), 30 000 (whole pattern), 5 000 (edge).

1. **An isolated overlapping pair is ill-posed.** For PbS(400)/ZnO(103) fitted alone,
   the best fits reach a *lower* χ² than the true parameters in about two thirds of
   runs, at every separation tested (0.5, 1, 2 FWHM), yet FWHM errors stay large
   (median 19 % at 0.5 FWHM). No optimizer can fix this; the information is not in
   the data window (Fig. 1–2).
2. **Williamson–Hall constraints make it well-posed.** In the whole 14-peak pattern
   the median worst-peak FWHM error of the best methods drops from 15 % (free, 59-D)
   to 9 % (shared η, 47-D) to 1.8 % (WH, 37-D); all-peak recovery rises from 25 % to
   75 % of runs, and D and ε of both phases come out within about 1–6 % (Fig. 4).
3. **Optimizer ranking, equal evaluation budget.** Multi-start TRF reached the
   best-known minimum in every XRD case. CMA-ES followed by TRF matched it in the
   constrained models at roughly half the wall time. Pure CMA-ES degraded at 59-D.
   DE, PSO and GWO did not reach the minimum in the whole-pattern problems
   (GWO in no XRD case at all). A claim that metaheuristics beat least squares is
   **not** supported by these data.
4. **Joint Tauc–Urbach fit.** Eg scatter fell from 39 meV (tangent at maximum slope)
   to 1–2 meV, and the conventional ln α fit overestimated Eu by a median 24–918 % depending
   on Eu, against errors within ±12 % (±4 % at Eu = 150 meV) for the joint fit. These data are generated by the fitted
   model, so this is an upper bound on the benefit (Fig. 3).
5. **XRD misspecification (study 4; 6 seeds, CMA-ES+TRF, 30 000 evaluations; Fig. 5).**
   Medians [IQR] of signed relative errors; `results/study4.csv`, `examples/summary.py`.
   * *Clean (S0):* D within −2.8 % (ZnO) and +0.4 % (PbS); ZnO ε −5.8 %.
   * *Glass hump (S1):* the naive fit biases PbS D by −10.5 % and PbS ε by −25.8 %,
     and the PbS(400)/ZnO(103) widths by about ±5.5 %. Background order 6 removes the bias
     (all D, ε within −3.0 %…−0.2 %).
   * *Instrument broadening (S2):* the naive fit puts the instrument width into the
     sample, so ZnO D comes out −12.8 % [−14.3, −11.8] (PbS D −2.8 %, PbS(400) FWHM +1.5 %).
     Giving the model the Caglioti function removes it (ZnO D −1.4 %).
   * *c-axis anisotropy (S3):* the isotropic fit sends ZnO D to its 500 nm upper bound in
     6/6 seeds and pushes all broadening into strain (ZnO ε +88 %). The non-(00l)
     peak widths stay fairly close (ZnO(103) −4.4 %), so the pattern looks fitted while
     D and ε are meaningless. A separate (00l) phase fixes it (ZnO D −3.6 %;
     fitted (00l) D 157 nm against 150 nm true). PbS is unaffected.
   * *Asymmetry (S4, no remedy implemented):* modest bias, D +1.2 % (ZnO) and +2.6 %
     (PbS), but ε +7.9 % for both phases.
   * *All four (S5):* naive ZnO D +557 % (bound hit in 2/6), PbS D −13.3 %; the remedied
     model brings D back to +1.0 % / +2.6 %, but ε stays +6.7 % / +8.4 %, about the
     asymmetry bias of S4.
   * *Is the misfit visible in χ²?* Not always. Poisson weights σ² = max(y, 1) (Neyman χ²)
     put a correct model above 1 at these count levels: on the clean data the
     **true** parameters give reduced χ² 1.037–1.096, and a textbook χ² test at
     p < 0.01 flags 2/6 clean fits. Measured against the clean-data maximum (1.096),
     hump (2.25), anisotropy (1.55), asymmetry (2.13) and the combination (3.73) are
     flagged in 6/6 seeds. **Instrument broadening is not detectable**: naive and
     remedied χ² differ by −0.09…+0.14 (reduced χ² 1.052 for both), because WH absorbs
     the Caglioti width into D and ε. So a good χ² does not show the size is right.
     The remedied S5 fit stays at 1.91 because asymmetry is not modelled.
   * *Optimizer failures:* 2 of 60 fits did not reach the minimum. S0 seed 0 reached
     reduced χ² 1.449, against 1.032 from MS-TRF on the same data (this outlier gives the
     +18 % PbS D in Fig. 5). S3 naive seed 3 reached 1.734 against 1.588. Both are kept in
     the CSV. In study 2 the same S0 dataset and seed reached 1.032, and the run is
     deterministic here regardless of BLAS threads, so the difference comes from the
     environment (library versions) the earlier CSV was produced in.
6. **Edge misspecification (study 5; 10 seeds, MS-TRF, 8 000 evaluations; Fig. 6).**
   Eg errors in meV, Eu errors in %; `results/study5.csv`.
   * *Clean (E0):* joint fit Eg +0.2 [−0.8, 0.8], Eu −0.4 %; tangent Eg +1.2 [−24.5, 32.1],
     Eu +85 %.
   * *Exciton (E1):* the base joint model is **worse than the tangent in bias**:
     Eg −45.4 [−54.4, −43.2] against −4.9 [−34.9, +32.1] for the tangent (which still
     scatters by ±30 meV). Reduced χ² 12.2 flags it in 10/10. With the exciton term:
     Eg +0.1, Eu −3.0 %, reduced χ² 0.96.
   * *Interference fringes (E2, no remedy implemented):* joint base Eg +13.2 meV and
     Eu +71 %; tangent Eg +57.7 meV and Eu +194 %. Reduced χ² 2.89 flags it 10/10.
   * *Scattering (E3):* joint base Eg +8.1 meV, Eu +63 % (tangent +102 meV, +78 %);
     the scattering term removes it (Eg +0.1 meV, Eu +0.2 %).
   * *Indirect gap (E4, true m = 2):* assuming m = 1/2 gives Eg +500 meV (joint) and
     +553 meV (tangent); the m = 2 fit gives +2.0 [−0.8, 2.3] meV, Eu −9.8 [−22, +2] %.
     BIC picks m = 2 in 10/10 seeds (ΔBIC median 645, minimum 495).
     The tangent **with the correct m = 2** is no rescue: Eg −70 [−98, −52] meV, two
     seeds at −1.30 and −1.59 eV, and no Urbach energy in 6/10 seeds. For m = 2 the
     Tauc plot (αE)^½ is a straight line, so "the point of maximum slope" is not
     defined and noise chooses it (twice in the transparent region). Even noise-free
     data give −43 meV. This is a weakness of the max-slope convention, not a code bug,
     and it is why other tangent conventions are needed (see limitations).
   * Here the χ² test is calibrated (Gaussian noise with known σ): no correctly specified
     fit was flagged (0/40), and every misspecified base fit was (10/10 in E1–E4).
   * Every misspecification is generated by the same function that the extended model
     fits (exciton Gaussian, (E/E_max)⁴ scattering), so the remedies are best cases.

<!-- FULL-STUDY:BEGIN -->
## Full study (30 seeds)

Findings, key numbers and all tables: [`results/full/SUMMARY.md`](results/full/SUMMARY.md).
Tables only: [`results/full/analysis/report.md`](results/full/analysis/report.md); figures: `figures/full/`; run environment: `results/full/environment.txt`.
<!-- FULL-STUDY:END -->

## Additional studies 6–8 (30 seeds)

Key numbers, what changed relative to the main findings, caveats and all tables:
[`results/full/SUMMARY_additional.md`](results/full/SUMMARY_additional.md). Figures:
`figures/full/fig8`–`fig10`.

* **Study 6, single-peak Scherrer baseline** on the study-4 datasets: ZnO(002), ZnO(101),
  PbS(200) and PbS(400) (alone and with ZnO(103)). Uncorrected and instrument-corrected
  widths are compared with the study-4 WH fits. For isolated reflections the whole Scherrer
  error (−31 to −57 %) comes from ignoring microstrain (by construction). Overlap adds
  −19 to −21 % for PbS(400) fitted alone.
* **Study 7, further Tauc conventions:** T2 fixed range (20–70 %) and T3 segmented with
  baseline, our own implementations inspired by Suram et al. (2016) and Makula et al.
  (2018). They cut the tangent's Eg scatter but keep biases of −14 to +28 meV. The joint fit
  is better in all 54 comparisons.
* **Study 8, semi-real overlap** from RRUFF raw profiles (`data/rruff/README.md`):
  free-pair recovery is 0/30, 3/30 and 23/30 at 0.5, 1 and 2 FWHM. A Caglioti width
  constraint from galena's other reflections mispredicts PbS(400) by +35.6 % and makes the
  fit worse.

```powershell
.venv\Scripts\python.exe examples\extra_studies.py --only study6,study7,study8
.venv\Scripts\python.exe examples\analyze_extra.py
```

## Known limitations

* Studies 4–5 cover a first set of misspecifications. No remedy exists yet for
  peak asymmetry (S4) or interference fringes (E2), and both leave measurable bias
  (full study: ε +3 %; Eg +13 meV, Eu +72 %). Each remedy fits the very function that
  generated the effect, so real data will be harder.
* The pilot studies above used the Neyman χ² (σ² = max(y, 1)), which reads high at low
  counts (+3 to +8 % per point at 30–80 counts). The full study used the Poisson deviance
  (`objective_type="deviance"`), which is calibrated: 1.016 per dof at the truth over 2,000
  clean patterns, the expected N/(N − 37). Pilot and full-study numbers are therefore not
  strictly comparable.
* Instrument broadening cannot be seen in the misfit statistic (study 4, S2: 0/30 flagged,
  ZnO D −11 %). The Caglioti parameters must come from a standard (LaB6/Si), not from the
  sample fit.
* Results are not bit-for-bit portable across environments (pilot study 2 vs study 4,
  seed 0). Package versions are recorded with every run; the reached-minimum criterion
  uses MS-TRF as the reference optimizer.
* Three tangent conventions are compared (study 7). T2 and T3 are our own implementations
  inspired by published procedures, not reproductions. None handles m = 2 well.
* Except for the semi-real overlap (study 8, two RRUFF mineral patterns), all data are
  synthetic. No real PbS/ZnO thin-film patterns or spectra have been fitted yet. In study 8
  the galena widths depend on hkl, so a smooth width-vs-angle constraint mispredicts them.
* The misfit test does not detect real profile-shape errors at a few hundred counts
  (study 8: 0/180 best pair fits flagged).

## Status and next steps (handover)

Done and tested (22 tests): misspecification options in the generators
(`synth.distorted_pattern`: glass hump, Caglioti instrument broadening, c-axis
anisotropy of ZnO (00l), low-angle asymmetry; `synth.absorption_edge`: exciton,
interference fringes, Rayleigh-like scattering, wrong Tauc exponent) and the
matching remedies in the models (`bg_order`, `instrument=`, `split_00l=True`;
`exciton=True`, `scatter=True`, `AbsorptionEdgeModel.bic`).

Pilot studies 4 and 5 are done (findings 5–6, Fig. 5–6, `examples/summary.py`).
**The full study is done:** 3,540 fits, 30 seeds, deviance objective, one uninterrupted
run of 7 h 16 min. Results are in `results/full/`, with findings, key numbers and all tables
in [`results/full/SUMMARY.md`](results/full/SUMMARY.md) and figures in `figures/full/`.
The misfit thresholds are Monte Carlo 99th percentiles on 2,000 clean patterns
(`examples/calibrate_threshold.py`).
**Additional studies 6–8 are done** (Scherrer baseline, Tauc conventions, semi-real RRUFF
overlap): [`results/full/SUMMARY_additional.md`](results/full/SUMMARY_additional.md),
figures 8–10. 40 tests pass.

Next:
1. Decide on remedies for asymmetry (e.g. split pseudo-Voigt with a 2θ-dependent
   asymmetry parameter) and interference fringes, or report them as known biases.
2. Real data: XRD and UV-Vis raw files of the PbS/ZnO samples. Check the width constraint
   on each phase before using it (study 8).

### Running the full study

```powershell
powershell -ExecutionPolicy Bypass -File .\run_full_study.ps1                       # Neyman chi2
powershell -ExecutionPolicy Bypass -File .\run_full_study.ps1 -Objective deviance   # Poisson deviance
```

`run_full_study.ps1` puts `<conda-base>\Library\bin` on PATH, sets one BLAS/OpenMP thread
per worker, and runs `examples/full_study.py` with the venv Python. It logs to
`results\full_study.log` as well as the screen. Order: study 4 (CMA-ES+TRF **and**
MS-TRF on every dataset), study 5, study 1, study 3, study 2 at 30k, then 10k and 60k.
Every finished fit is appended to `results\full\<part>.csv` at once, and each finished
part is committed to git. The run is resumable: run the same command again after an
interruption and finished fits are skipped (tested with a hard kill of the process tree).
Each run appends its environment to `results\full\environment.txt`.
Then:

```powershell
.venv\Scripts\python.exe examples\calibrate_threshold.py --n 2000 --objective deviance
.venv\Scripts\python.exe examples\analyze_full.py
```

The first command writes the misfit thresholds to `results\full\thresholds.json`. The
second writes the statistics to `results\full\analysis\`, the figures to `figures\full\`,
and the README block. `results\full\SUMMARY.md` (findings) is written by hand.

Estimated run time (the actual run took 7 h 16 min), from measured per-fit times
(6 workers, 1 BLAS thread each; 10k and 60k assumed linear in evaluations; deviance
about 4 % slower than Neyman):

| part | fits | estimate |
|---|---|---|
| study 4, 30 seeds, 2 optimizers | 600 | ~2.0 h |
| study 5, 30 seeds | 420 | ~1 min |
| study 1, 30 seeds | 540 | ~5 min |
| study 3, 30 seeds | 360 | ~1 min |
| study 2, 30 seeds, 30k | 540 | ~1.7 h |
| study 2 sweep, 10k + 60k | 1080 | ~0.6 h + ~3.3 h |
| **total** | 3540 | **~7.6 h (plan for 8–9 h)** |
