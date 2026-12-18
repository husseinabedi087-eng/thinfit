# Additional studies 6-8: tables

Wilcoxon signed-rank tests are two-sided and paired by seed; p_holm is Holm-corrected within each table; median_diff (effect size) is the median of the paired differences (first minus second).

## Study 6: single-peak Scherrer baseline vs whole-pattern WH
Single reflection in a +-0.8 deg window, pseudo-Voigt + Ka2 + linear background, deviance, MS-TRF, 3000 evaluations. (a) uncorrected FWHM; (b) instrument removed in quadrature with the true Caglioti function (zero in S0, S1, S3, S4). Truth: phase D (ZnO 60 nm, PbS 30 nm; ZnO(002) in S3/S5: c-axis 150 nm). 'strain-only bias' = Scherrer applied to the exact sample FWHM, i.e. the error that comes from ignoring microstrain alone (by construction).

### Signed D errors, median [IQR]
| scenario | label | n | D err (a) uncorrected % | D err (b) instrument-corrected % | strain-only bias % | (b) minus strain-only % | D_b undefined | median dev/dof |
|---|---|---|---|---|---|---|---|---|
| S0 clean | ZnO(002) | 30 | -34.1 [-34.3, -33.6] | -34.1 [-34.3, -33.6] | -33.9 [-33.9, -33.8] | -0.2 [-0.4, +0.2] | 0/30 | 0.98 |
| S0 clean | ZnO(101) | 30 | -35.6 [-36.2, -34.3] | -35.6 [-36.2, -34.3] | -35.0 [-35.0, -35.0] | -0.6 [-1.2, +0.6] | 0/30 | 1.01 |
| S0 clean | PbS(200) | 30 | -30.9 [-31.2, -30.6] | -30.9 [-31.2, -30.6] | -31.0 [-31.0, -31.0] | +0.1 [-0.3, +0.4] | 0/30 | 1.04 |
| S0 clean | PbS(400) | 30 | -70.6 [-76.2, -64.6] | -70.6 [-76.2, -64.6] | -47.3 [-47.3, -47.3] | -23.3 [-28.9, -17.3] | 0/30 | 2.50 |
| S0 clean | PbS(400) + ZnO(103) | 30 | -48.1 [-51.8, -40.0] | -48.1 [-51.8, -40.0] | -47.3 [-47.3, -47.3] | -0.8 [-4.5, +7.4] | 0/30 | 1.00 |
| S1 hump | ZnO(002) | 30 | -34.1 [-34.4, -33.7] | -34.1 [-34.4, -33.7] | -33.9 [-33.9, -33.8] | -0.2 [-0.5, +0.1] | 0/30 | 0.98 |
| S1 hump | ZnO(101) | 30 | -35.8 [-36.4, -34.8] | -35.8 [-36.4, -34.8] | -35.0 [-35.0, -35.0] | -0.8 [-1.4, +0.1] | 0/30 | 1.02 |
| S1 hump | PbS(200) | 30 | -31.0 [-31.3, -30.5] | -31.0 [-31.3, -30.5] | -31.0 [-31.0, -31.0] | -0.0 [-0.4, +0.5] | 0/30 | 1.04 |
| S1 hump | PbS(400) | 30 | -70.6 [-75.6, -64.6] | -70.6 [-75.6, -64.6] | -47.3 [-47.3, -47.3] | -23.3 [-28.3, -17.3] | 0/30 | 2.61 |
| S1 hump | PbS(400) + ZnO(103) | 30 | -47.2 [-51.7, -41.9] | -47.2 [-51.7, -41.9] | -47.3 [-47.3, -47.3] | +0.1 [-4.4, +5.4] | 0/30 | 0.99 |
| S2 instrument | ZnO(002) | 30 | -38.0 [-38.3, -37.7] | -34.1 [-34.4, -33.7] | -33.9 [-33.9, -33.8] | -0.2 [-0.5, +0.1] | 0/30 | 0.98 |
| S2 instrument | ZnO(101) | 30 | -39.3 [-39.8, -38.4] | -35.7 [-36.3, -34.6] | -35.0 [-35.0, -35.0] | -0.7 [-1.3, +0.5] | 0/30 | 1.03 |
| S2 instrument | PbS(200) | 30 | -32.2 [-32.4, -31.9] | -30.9 [-31.2, -30.6] | -31.0 [-31.0, -31.0] | +0.1 [-0.2, +0.4] | 0/30 | 1.03 |
| S2 instrument | PbS(400) | 30 | -69.9 [-75.8, -64.7] | -69.8 [-75.8, -64.6] | -47.3 [-47.3, -47.3] | -22.5 [-28.5, -17.2] | 0/30 | 2.40 |
| S2 instrument | PbS(400) + ZnO(103) | 30 | -46.4 [-51.6, -41.3] | -45.9 [-51.2, -40.6] | -47.3 [-47.3, -47.3] | +1.4 [-3.9, +6.7] | 0/30 | 0.97 |
| S3 anisotropy | ZnO(002) | 30 | -56.4 [-56.6, -55.6] | -56.4 [-56.6, -55.6] | -56.1 [-56.2, -56.1] | -0.2 [-0.5, +0.5] | 0/30 | 0.98 |
| S3 anisotropy | ZnO(101) | 30 | -35.1 [-36.2, -34.5] | -35.1 [-36.2, -34.5] | -35.0 [-35.0, -35.0] | -0.1 [-1.2, +0.5] | 0/30 | 0.98 |
| S3 anisotropy | PbS(200) | 30 | -30.9 [-31.3, -30.7] | -30.9 [-31.3, -30.7] | -31.0 [-31.0, -31.0] | +0.0 [-0.4, +0.3] | 0/30 | 1.05 |
| S3 anisotropy | PbS(400) | 30 | -70.3 [-75.8, -64.9] | -70.3 [-75.8, -64.9] | -47.3 [-47.3, -47.3] | -23.0 [-28.5, -17.6] | 0/30 | 2.66 |
| S3 anisotropy | PbS(400) + ZnO(103) | 30 | -45.3 [-48.7, -39.5] | -45.3 [-48.7, -39.5] | -47.3 [-47.3, -47.3] | +2.0 [-1.4, +7.8] | 0/30 | 0.98 |
| S4 asymmetry | ZnO(002) | 30 | -34.7 [-35.2, -34.2] | -34.7 [-35.2, -34.2] | -33.9 [-33.9, -33.8] | -0.8 [-1.3, -0.3] | 0/30 | 4.43 |
| S4 asymmetry | ZnO(101) | 30 | -35.8 [-36.5, -35.0] | -35.8 [-36.5, -35.0] | -35.0 [-35.0, -35.0] | -0.8 [-1.6, +0.0] | 0/30 | 1.55 |
| S4 asymmetry | PbS(200) | 30 | -31.2 [-31.5, -30.7] | -31.2 [-31.5, -30.7] | -31.0 [-31.0, -31.0] | -0.3 [-0.5, +0.3] | 0/30 | 6.28 |
| S4 asymmetry | PbS(400) | 30 | -71.4 [-76.1, -63.9] | -71.4 [-76.1, -63.9] | -47.3 [-47.3, -47.3] | -24.0 [-28.8, -16.6] | 0/30 | 2.60 |
| S4 asymmetry | PbS(400) + ZnO(103) | 30 | -52.3 [-54.7, -48.1] | -52.3 [-54.7, -48.1] | -47.3 [-47.3, -47.3] | -4.9 [-7.4, -0.8] | 0/30 | 0.97 |
| S5 combined | ZnO(002) | 30 | -63.2 [-63.4, -62.9] | -57.4 [-57.7, -56.9] | -56.1 [-56.2, -56.1] | -1.3 [-1.6, -0.8] | 0/30 | 3.37 |
| S5 combined | ZnO(101) | 30 | -39.4 [-40.5, -38.6] | -35.8 [-37.1, -34.9] | -35.0 [-35.0, -35.0] | -0.8 [-2.1, +0.2] | 0/30 | 1.65 |
| S5 combined | PbS(200) | 30 | -32.2 [-32.4, -31.8] | -31.0 [-31.2, -30.5] | -31.0 [-31.0, -31.0] | +0.0 [-0.2, +0.5] | 0/30 | 5.97 |
| S5 combined | PbS(400) | 30 | -71.5 [-76.2, -64.4] | -71.4 [-76.2, -64.2] | -47.3 [-47.3, -47.3] | -24.1 [-28.9, -16.9] | 0/30 | 2.50 |
| S5 combined | PbS(400) + ZnO(103) | 30 | -51.5 [-55.4, -46.4] | -51.8 [-55.2, -46.0] | -47.3 [-47.3, -47.3] | -4.5 [-7.9, +1.3] | 1/30 | 1.01 |

### Strain-only bias (Scherrer on the exact sample width), per reflection
| label | D_true_nm | median | min | max |
|---|---|---|---|---|
| PbS(200) | 30 | -31 | -31 | -30.9 |
| PbS(400) | 30 | -47.3 | -47.3 | -47.3 |
| PbS(400) + ZnO(103) | 30 | -47.3 | -47.3 | -47.3 |
| ZnO(002) | 60 | -33.9 | -33.9 | -33.8 |
| ZnO(002) | 150 | -56.1 | -56.2 | -56.1 |
| ZnO(101) | 60 | -35 | -35 | -35 |

### Study-4 WH reference (better of two fits), signed D errors
| scenario | kind | n | ZnO D err % | ZnO(002)/(00l) D err % | PbS D err % |
|---|---|---|---|---|---|
| S0 clean | WH best | 30 | -1.7 [-3.7, +2.8] | -1.7 [-3.7, +2.8] | +0.4 [-0.6, +1.5] |
| S0 clean | WH naive | 30 | -1.7 [-3.7, +2.8] | -1.7 [-3.7, +2.8] | +0.4 [-0.6, +1.5] |
| S1 hump | WH best | 30 | -1.8 [-4.7, +3.5] | -1.8 [-4.7, +3.5] | -1.8 [-3.7, -0.3] |
| S1 hump | WH naive | 30 | +4.3 [+1.7, +8.1] | +4.3 [+1.7, +8.1] | -8.4 [-10.0, -7.3] |
| S2 instrument | WH best | 30 | -0.5 [-3.5, +2.8] | -0.5 [-3.5, +2.8] | +0.2 [-0.7, +1.5] |
| S2 instrument | WH naive | 30 | -12.2 [-14.4, -9.8] | -12.2 [-14.4, -9.8] | -3.3 [-4.2, -2.1] |
| S3 anisotropy | WH best | 30 | -2.2 [-6.5, +5.3] | -1.0 [-12.1, +14.9] | -0.0 [-1.2, +1.1] |
| S3 anisotropy | WH naive | 30 | +733.3 [+733.3, +733.3] | +733.3 [+733.3, +733.3] | -0.6 [-1.8, +0.7] |
| S4 asymmetry | WH best | 30 | -1.4 [-3.6, +1.7] | -1.4 [-3.6, +1.7] | +0.1 [-1.6, +1.6] |
| S4 asymmetry | WH naive | 30 | -1.4 [-3.6, +1.7] | -1.4 [-3.6, +1.7] | +0.1 [-1.6, +1.6] |
| S5 combined | WH best | 30 | +2.8 [-3.8, +8.3] | -5.4 [-20.1, +9.3] | -1.0 [-2.9, +0.4] |
| S5 combined | WH naive | 30 | +538.8 [+389.7, +713.2] | +538.8 [+389.7, +713.2] | -13.8 [-15.2, -13.1] |

### Scherrer vs WH, absolute % errors (Wilcoxon paired by seed, Holm across the table)
| scenario | reflection | scherrer | wh_model | n | median_abs_scherrer | median_abs_wh | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|---|---|
| S0 clean | ZnO(002) | a | naive | 30 | 34.1 | 3.45 | 30.6 | <1e-4 | <1e-4 |
| S0 clean | ZnO(002) | b | naive | 30 | 34.1 | 3.45 | 30.6 | <1e-4 | <1e-4 |
| S0 clean | ZnO(101) | a | naive | 30 | 35.6 | 3.45 | 31.9 | <1e-4 | <1e-4 |
| S0 clean | ZnO(101) | b | naive | 30 | 35.6 | 3.45 | 31.9 | <1e-4 | <1e-4 |
| S0 clean | PbS(200) | a | naive | 30 | 30.9 | 1.51 | 29.2 | <1e-4 | <1e-4 |
| S0 clean | PbS(200) | b | naive | 30 | 30.9 | 1.51 | 29.2 | <1e-4 | <1e-4 |
| S0 clean | PbS(400) | a | naive | 30 | 70.6 | 1.51 | 68.7 | <1e-4 | <1e-4 |
| S0 clean | PbS(400) | b | naive | 30 | 70.6 | 1.51 | 68.7 | <1e-4 | <1e-4 |
| S0 clean | PbS(400) + ZnO(103) | a | naive | 30 | 48.1 | 1.51 | 45.6 | <1e-4 | <1e-4 |
| S0 clean | PbS(400) + ZnO(103) | b | naive | 30 | 48.1 | 1.51 | 45.6 | <1e-4 | <1e-4 |
| S1 hump | ZnO(002) | a | remedy | 30 | 34.1 | 4.07 | 30 | <1e-4 | <1e-4 |
| S1 hump | ZnO(002) | b | remedy | 30 | 34.1 | 4.07 | 30 | <1e-4 | <1e-4 |
| S1 hump | ZnO(101) | a | remedy | 30 | 35.8 | 4.07 | 31.6 | <1e-4 | <1e-4 |
| S1 hump | ZnO(101) | b | remedy | 30 | 35.8 | 4.07 | 31.6 | <1e-4 | <1e-4 |
| S1 hump | PbS(200) | a | remedy | 30 | 31 | 1.96 | 28.8 | <1e-4 | <1e-4 |
| S1 hump | PbS(200) | b | remedy | 30 | 31 | 1.96 | 28.8 | <1e-4 | <1e-4 |
| S1 hump | PbS(400) | a | remedy | 30 | 70.6 | 1.96 | 68.4 | <1e-4 | <1e-4 |
| S1 hump | PbS(400) | b | remedy | 30 | 70.6 | 1.96 | 68.4 | <1e-4 | <1e-4 |
| S1 hump | PbS(400) + ZnO(103) | a | remedy | 30 | 47.2 | 1.96 | 44.9 | <1e-4 | <1e-4 |
| S1 hump | PbS(400) + ZnO(103) | b | remedy | 30 | 47.2 | 1.96 | 44.9 | <1e-4 | <1e-4 |
| S2 instrument | ZnO(002) | a | remedy | 30 | 38 | 3.17 | 34.6 | <1e-4 | <1e-4 |
| S2 instrument | ZnO(002) | b | remedy | 30 | 34.1 | 3.17 | 30.7 | <1e-4 | <1e-4 |
| S2 instrument | ZnO(101) | a | remedy | 30 | 39.3 | 3.17 | 36.1 | <1e-4 | <1e-4 |
| S2 instrument | ZnO(101) | b | remedy | 30 | 35.7 | 3.17 | 32.4 | <1e-4 | <1e-4 |
| S2 instrument | PbS(200) | a | remedy | 30 | 32.2 | 1.4 | 30.7 | <1e-4 | <1e-4 |
| S2 instrument | PbS(200) | b | remedy | 30 | 30.9 | 1.4 | 29.5 | <1e-4 | <1e-4 |
| S2 instrument | PbS(400) | a | remedy | 30 | 69.9 | 1.4 | 69.3 | <1e-4 | <1e-4 |
| S2 instrument | PbS(400) | b | remedy | 30 | 69.8 | 1.4 | 69.2 | <1e-4 | <1e-4 |
| S2 instrument | PbS(400) + ZnO(103) | a | remedy | 30 | 46.4 | 1.4 | 44.6 | <1e-4 | <1e-4 |
| S2 instrument | PbS(400) + ZnO(103) | b | remedy | 30 | 45.9 | 1.4 | 44.1 | <1e-4 | <1e-4 |
| S3 anisotropy | ZnO(002) | a | remedy | 30 | 56.4 | 14.8 | 41.4 | <1e-4 | <1e-4 |
| S3 anisotropy | ZnO(002) | b | remedy | 30 | 56.4 | 14.8 | 41.4 | <1e-4 | <1e-4 |
| S3 anisotropy | ZnO(101) | a | remedy | 30 | 35.1 | 6.47 | 29.3 | <1e-4 | <1e-4 |
| S3 anisotropy | ZnO(101) | b | remedy | 30 | 35.1 | 6.47 | 29.3 | <1e-4 | <1e-4 |
| S3 anisotropy | PbS(200) | a | remedy | 30 | 30.9 | 1.21 | 29.6 | <1e-4 | <1e-4 |
| S3 anisotropy | PbS(200) | b | remedy | 30 | 30.9 | 1.21 | 29.6 | <1e-4 | <1e-4 |
| S3 anisotropy | PbS(400) | a | remedy | 30 | 70.3 | 1.21 | 69.9 | <1e-4 | <1e-4 |
| S3 anisotropy | PbS(400) | b | remedy | 30 | 70.3 | 1.21 | 69.9 | <1e-4 | <1e-4 |
| S3 anisotropy | PbS(400) + ZnO(103) | a | remedy | 30 | 45.3 | 1.21 | 44 | <1e-4 | <1e-4 |
| S3 anisotropy | PbS(400) + ZnO(103) | b | remedy | 30 | 45.3 | 1.21 | 44 | <1e-4 | <1e-4 |
| S4 asymmetry | ZnO(002) | a | naive | 30 | 34.7 | 3.38 | 31.7 | <1e-4 | <1e-4 |
| S4 asymmetry | ZnO(002) | b | naive | 30 | 34.7 | 3.38 | 31.7 | <1e-4 | <1e-4 |
| S4 asymmetry | ZnO(101) | a | naive | 30 | 35.8 | 3.38 | 33 | <1e-4 | <1e-4 |
| S4 asymmetry | ZnO(101) | b | naive | 30 | 35.8 | 3.38 | 33 | <1e-4 | <1e-4 |
| S4 asymmetry | PbS(200) | a | naive | 30 | 31.2 | 1.74 | 29.8 | <1e-4 | <1e-4 |
| S4 asymmetry | PbS(200) | b | naive | 30 | 31.2 | 1.74 | 29.8 | <1e-4 | <1e-4 |
| S4 asymmetry | PbS(400) | a | naive | 30 | 71.4 | 1.74 | 70.7 | <1e-4 | <1e-4 |
| S4 asymmetry | PbS(400) | b | naive | 30 | 71.4 | 1.74 | 70.7 | <1e-4 | <1e-4 |
| S4 asymmetry | PbS(400) + ZnO(103) | a | naive | 30 | 52.3 | 1.74 | 51 | <1e-4 | <1e-4 |
| S4 asymmetry | PbS(400) + ZnO(103) | b | naive | 30 | 52.3 | 1.74 | 51 | <1e-4 | <1e-4 |
| S5 combined | ZnO(002) | a | remedy | 30 | 63.2 | 18.4 | 45.4 | <1e-4 | <1e-4 |
| S5 combined | ZnO(002) | b | remedy | 30 | 57.4 | 18.4 | 39.8 | <1e-4 | <1e-4 |
| S5 combined | ZnO(101) | a | remedy | 30 | 39.4 | 5.58 | 34.2 | <1e-4 | <1e-4 |
| S5 combined | ZnO(101) | b | remedy | 30 | 35.8 | 5.58 | 30.4 | <1e-4 | <1e-4 |
| S5 combined | PbS(200) | a | remedy | 30 | 32.2 | 1.44 | 30.5 | <1e-4 | <1e-4 |
| S5 combined | PbS(200) | b | remedy | 30 | 31 | 1.44 | 29.3 | <1e-4 | <1e-4 |
| S5 combined | PbS(400) | a | remedy | 30 | 71.5 | 1.44 | 70 | <1e-4 | <1e-4 |
| S5 combined | PbS(400) | b | remedy | 30 | 71.4 | 1.44 | 69.9 | <1e-4 | <1e-4 |
| S5 combined | PbS(400) + ZnO(103) | a | remedy | 30 | 52.3 | 1.44 | 50.2 | <1e-4 | <1e-4 |
| S5 combined | PbS(400) + ZnO(103) | b | remedy | 29 | 51.8 | 1.44 | 49.9 | <1e-4 | <1e-4 |

## Study 7: further Tauc conventions vs the joint fit
T1 = the existing max-slope tangent (unchanged; it reproduces the study-3/5 tangent values exactly). T2 = fixed-range: straight line through the Tauc points between 20 % and 70 % of the value at the highest energy, after subtracting the spectrum minimum. T3 = segmented with baseline: Savitzky-Golay smoothing (window 11, order 2), recursive split into linear segments (R^2 >= 0.990; split at the point farthest from the end-to-end chord; segments shorter than 10 points are not split further), steepest segment with >= 10 points as the Tauc line, the segment just below it as baseline, Eg at their crossing (x-intercept without a baseline). **T2 and T3 are our own implementations inspired by Suram et al. (2016) and Makula et al. (2018), not reproductions of their procedures.** Urbach energy for every convention: the existing ln(alpha) window relative to that convention's own Eg. m = 1/2 except E4, where each convention is run with m = 1/2 and m = 2.

### Errors, median [IQR]
| condition | method | n | Eg err (meV) | |Eg err| (meV) | Eu err (%) | Eg defined | Eu defined |
|---|---|---|---|---|---|---|---|
| Eu 30 meV | T1 max-slope | 30 | -5.7 [-10.7, +12.9] | 12.6 [6.2, 23.7] | +1990.6 [+810.6, +3932.1] | 30/30 | 28/30 |
| Eu 30 meV | T2 fixed-range | 30 | -11.6 [-15.3, -10.2] | 11.6 [10.2, 15.3] | +2301.3 [+1082.7, +4202.4] | 30/30 | 24/30 |
| Eu 30 meV | T3 segmented | 30 | -9.5 [-11.4, -7.8] | 9.5 [7.8, 11.4] | +1600.8 [+1013.3, +3500.3] | 30/30 | 24/30 |
| Eu 30 meV | joint best (MS-TRF) | 30 | -0.1 [-0.7, +0.6] | 0.7 [0.4, 0.9] | -0.4 [-4.7, +3.3] | 30/30 | 30/30 |
| Eu 80 meV | T1 max-slope | 30 | -5.7 [-10.7, +12.9] | 12.6 [6.2, 23.7] | +93.1 [+66.0, +126.6] | 30/30 | 30/30 |
| Eu 80 meV | T2 fixed-range | 30 | -11.2 [-13.7, -9.2] | 11.2 [9.2, 13.7] | +108.7 [+76.9, +135.3] | 30/30 | 30/30 |
| Eu 80 meV | T3 segmented | 30 | +4.9 [+3.7, +6.7] | 4.9 [3.7, 6.7] | +83.2 [+64.6, +112.0] | 30/30 | 30/30 |
| Eu 80 meV | joint best (MS-TRF) | 30 | +0.0 [-0.7, +0.9] | 0.9 [0.5, 1.3] | -0.1 [-1.8, +2.6] | 30/30 | 30/30 |
| Eu 150 meV | T1 max-slope | 30 | -5.7 [-10.7, +12.9] | 12.6 [6.2, 23.7] | +26.5 [+15.8, +33.7] | 30/30 | 30/30 |
| Eu 150 meV | T2 fixed-range | 30 | -9.8 [-12.0, -7.3] | 9.8 [7.3, 12.0] | +25.4 [+17.6, +35.0] | 30/30 | 30/30 |
| Eu 150 meV | T3 segmented | 30 | +28.3 [+26.4, +32.7] | 28.3 [26.4, 32.7] | +19.8 [+16.1, +23.1] | 30/30 | 30/30 |
| Eu 150 meV | joint best (MS-TRF) | 30 | +0.3 [-0.8, +1.2] | 1.2 [0.5, 1.6] | +0.4 [-1.2, +1.9] | 30/30 | 30/30 |
| E0 clean | T1 max-slope | 30 | -5.7 [-10.7, +12.9] | 12.6 [6.2, 23.7] | +93.1 [+66.0, +126.6] | 30/30 | 30/30 |
| E0 clean | T2 fixed-range | 30 | -11.2 [-13.7, -9.2] | 11.2 [9.2, 13.7] | +108.7 [+76.9, +135.3] | 30/30 | 30/30 |
| E0 clean | T3 segmented | 30 | +4.9 [+3.7, +6.7] | 4.9 [3.7, 6.7] | +83.2 [+64.6, +112.0] | 30/30 | 30/30 |
| E0 clean | joint base (joint_base) | 30 | +0.0 [-0.7, +0.9] | 0.9 [0.5, 1.3] | -0.1 [-1.8, +2.6] | 30/30 | 30/30 |
| E0 clean | joint best (joint_base) | 30 | +0.0 [-0.7, +0.9] | 0.9 [0.5, 1.3] | -0.1 [-1.8, +2.6] | 30/30 | 30/30 |
| E1 exciton | T1 max-slope | 30 | -6.3 [-13.9, +10.0] | 12.6 [6.5, 28.2] | +4.5 [-3.4, +24.3] | 30/30 | 30/30 |
| E1 exciton | T2 fixed-range | 30 | -11.2 [-13.7, -9.2] | 11.2 [9.2, 13.7] | +15.4 [+5.0, +23.3] | 30/30 | 30/30 |
| E1 exciton | T3 segmented | 30 | +49.4 [+47.2, +51.0] | 49.4 [47.2, 51.0] | -18.1 [-22.2, -14.4] | 30/30 | 30/30 |
| E1 exciton | joint base (joint_base) | 30 | -48.0 [-51.7, -43.0] | 48.0 [43.0, 51.7] | +59.7 [+48.8, +66.2] | 30/30 | 30/30 |
| E1 exciton | joint best (joint_extended) | 30 | +0.3 [-0.9, +1.5] | 1.1 [0.6, 2.2] | -1.6 [-4.1, +4.0] | 30/30 | 30/30 |
| E2 fringes | T1 max-slope | 30 | +68.7 [+58.7, +73.4] | 68.7 [58.7, 73.4] | +157.4 [+139.8, +176.5] | 30/30 | 30/30 |
| E2 fringes | T2 fixed-range | 30 | +34.8 [+30.8, +37.8] | 34.8 [30.8, 37.8] | +234.1 [+217.0, +252.8] | 30/30 | 30/30 |
| E2 fringes | T3 segmented | 30 | +26.8 [+24.7, +29.6] | 26.8 [24.7, 29.6] | +254.2 [+230.5, +274.4] | 30/30 | 30/30 |
| E2 fringes | joint base (joint_base) | 30 | +13.5 [+12.5, +14.2] | 13.5 [12.5, 14.2] | +72.1 [+69.4, +74.7] | 30/30 | 30/30 |
| E2 fringes | joint best (joint_base) | 30 | +13.5 [+12.5, +14.2] | 13.5 [12.5, 14.2] | +72.1 [+69.4, +74.7] | 30/30 | 30/30 |
| E3 scatter | T1 max-slope | 30 | +87.7 [+67.3, +106.7] | 87.7 [67.3, 106.7] | +83.2 [+69.8, +106.8] | 30/30 | 30/30 |
| E3 scatter | T2 fixed-range | 30 | +12.7 [+10.1, +14.9] | 12.7 [10.1, 14.9] | +166.3 [+140.9, +184.0] | 30/30 | 30/30 |
| E3 scatter | T3 segmented | 30 | +32.2 [+30.1, +35.2] | 32.2 [30.1, 35.2] | +133.6 [+124.0, +146.7] | 30/30 | 30/30 |
| E3 scatter | joint base (joint_base) | 30 | +8.3 [+7.5, +9.0] | 8.3 [7.5, 9.0] | +63.8 [+61.3, +66.2] | 30/30 | 30/30 |
| E3 scatter | joint best (joint_extended) | 30 | +0.0 [-0.9, +0.9] | 0.9 [0.4, 1.4] | -1.1 [-2.9, +3.2] | 30/30 | 30/30 |
| E4 indirect | T1 max-slope | 30 | +556.9 [+554.6, +560.1] | 556.9 [554.6, 560.1] | +192.3 [+184.6, +200.2] | 30/30 | 30/30 |
| E4 indirect | T1 max-slope (m = 2) | 30 | -73.9 [-113.3, -54.4] | 73.9 [54.4, 113.3] | +981.7 [+562.2, +2280.3] | 30/30 | 12/30 |
| E4 indirect | T2 fixed-range | 30 | +494.4 [+491.4, +498.1] | 494.4 [491.4, 498.1] | +155.2 [+148.8, +163.0] | 30/30 | 30/30 |
| E4 indirect | T2 fixed-range (m = 2) | 30 | -79.4 [-96.9, -58.2] | 79.4 [58.2, 96.9] | +803.7 [+321.5, +1905.7] | 30/30 | 14/30 |
| E4 indirect | T3 segmented | 30 | +684.3 [+658.2, +700.9] | 684.3 [658.2, 700.9] | +276.2 [+254.1, +286.1] | 29/30 | 29/30 |
| E4 indirect | T3 segmented (m = 2) | 30 | +137.3 [+106.6, +146.9] | 137.3 [106.6, 146.9] | +352.5 [+202.9, +462.4] | 30/30 | 29/30 |
| E4 indirect | joint base (joint_m0.5) | 30 | +498.3 [+496.0, +500.4] | 498.3 [496.0, 500.4] | +187.5 [+185.5, +190.9] | 30/30 | 30/30 |
| E4 indirect | joint best (joint_m2) | 30 | +0.2 [-1.1, +2.1] | 1.4 [0.6, 2.8] | +1.1 [-14.1, +10.5] | 30/30 | 30/30 |

### T2 points used and T3 segmentation (medians)
| condition | m | T2 median points | baseline_used | median_segments | median_tauc_points |
|---|---|---|---|---|---|
| Eu 30 meV | 0.5 | 41 | 30/30 | 21 | 81 |
| Eu 80 meV | 0.5 | 41 | 30/30 | 20 | 80 |
| Eu 150 meV | 0.5 | 41 | 30/30 | 20 | 78 |
| E0 clean | 0.5 | 41 | 30/30 | 20 | 80 |
| E1 exciton | 0.5 | 41 | 30/30 | 21 | 74 |
| E2 fringes | 0.5 | 35 | 30/30 | 20.5 | 79 |
| E3 scatter | 0.5 | 42 | 30/30 | 20 | 80 |
| E4 indirect | 0.5 | 17.5 | 29/30 | 29 | 14 |
| E4 indirect | 2 | 46 | 30/30 | 23 | 68 |

### Each convention vs the joint fit (absolute errors; Wilcoxon paired by seed, Holm across the table)
| condition | convention | vs | metric | n | median_convention | median_joint | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|---|---|
| Eu 30 meV | T1 max-slope | joint best (MS-TRF) | abs Eg error (meV) | 30 | 12.6 | 0.653 | 12.4 | <1e-4 | <1e-4 |
| Eu 30 meV | T1 max-slope | joint best (MS-TRF) | abs Eu error (%) | 28 | 1.99e+03 | 4.51 | 1.99e+03 | <1e-4 | <1e-4 |
| Eu 30 meV | T2 fixed-range | joint best (MS-TRF) | abs Eg error (meV) | 30 | 11.6 | 0.653 | 11.2 | <1e-4 | <1e-4 |
| Eu 30 meV | T2 fixed-range | joint best (MS-TRF) | abs Eu error (%) | 24 | 2.3e+03 | 4.51 | 2.3e+03 | <1e-4 | <1e-4 |
| Eu 30 meV | T3 segmented | joint best (MS-TRF) | abs Eg error (meV) | 30 | 9.47 | 0.653 | 9.08 | <1e-4 | <1e-4 |
| Eu 30 meV | T3 segmented | joint best (MS-TRF) | abs Eu error (%) | 24 | 1.6e+03 | 4.51 | 1.59e+03 | <1e-4 | <1e-4 |
| Eu 80 meV | T1 max-slope | joint best (MS-TRF) | abs Eg error (meV) | 30 | 12.6 | 0.857 | 12 | <1e-4 | <1e-4 |
| Eu 80 meV | T1 max-slope | joint best (MS-TRF) | abs Eu error (%) | 30 | 93.1 | 2.05 | 90.5 | <1e-4 | <1e-4 |
| Eu 80 meV | T2 fixed-range | joint best (MS-TRF) | abs Eg error (meV) | 30 | 11.2 | 0.857 | 10.5 | <1e-4 | <1e-4 |
| Eu 80 meV | T2 fixed-range | joint best (MS-TRF) | abs Eu error (%) | 30 | 109 | 2.05 | 104 | <1e-4 | <1e-4 |
| Eu 80 meV | T3 segmented | joint best (MS-TRF) | abs Eg error (meV) | 30 | 4.93 | 0.857 | 3.82 | <1e-4 | <1e-4 |
| Eu 80 meV | T3 segmented | joint best (MS-TRF) | abs Eu error (%) | 30 | 83.2 | 2.05 | 79.6 | <1e-4 | <1e-4 |
| Eu 150 meV | T1 max-slope | joint best (MS-TRF) | abs Eg error (meV) | 30 | 12.6 | 1.15 | 12.1 | <1e-4 | <1e-4 |
| Eu 150 meV | T1 max-slope | joint best (MS-TRF) | abs Eu error (%) | 30 | 26.5 | 1.72 | 23.8 | <1e-4 | <1e-4 |
| Eu 150 meV | T2 fixed-range | joint best (MS-TRF) | abs Eg error (meV) | 30 | 9.82 | 1.15 | 8.71 | <1e-4 | <1e-4 |
| Eu 150 meV | T2 fixed-range | joint best (MS-TRF) | abs Eu error (%) | 30 | 25.4 | 1.72 | 24.1 | <1e-4 | <1e-4 |
| Eu 150 meV | T3 segmented | joint best (MS-TRF) | abs Eg error (meV) | 30 | 28.3 | 1.15 | 27.3 | <1e-4 | <1e-4 |
| Eu 150 meV | T3 segmented | joint best (MS-TRF) | abs Eu error (%) | 30 | 19.8 | 1.72 | 18.1 | <1e-4 | <1e-4 |
| E0 clean | T1 max-slope | joint best (joint_base) | abs Eg error (meV) | 30 | 12.6 | 0.857 | 12 | <1e-4 | <1e-4 |
| E0 clean | T1 max-slope | joint best (joint_base) | abs Eu error (%) | 30 | 93.1 | 2.05 | 90.5 | <1e-4 | <1e-4 |
| E0 clean | T2 fixed-range | joint best (joint_base) | abs Eg error (meV) | 30 | 11.2 | 0.857 | 10.5 | <1e-4 | <1e-4 |
| E0 clean | T2 fixed-range | joint best (joint_base) | abs Eu error (%) | 30 | 109 | 2.05 | 104 | <1e-4 | <1e-4 |
| E0 clean | T3 segmented | joint best (joint_base) | abs Eg error (meV) | 30 | 4.93 | 0.857 | 3.82 | <1e-4 | <1e-4 |
| E0 clean | T3 segmented | joint best (joint_base) | abs Eu error (%) | 30 | 83.2 | 2.05 | 79.6 | <1e-4 | <1e-4 |
| E1 exciton | T1 max-slope | joint best (joint_extended) | abs Eg error (meV) | 30 | 12.6 | 1.08 | 11.4 | <1e-4 | <1e-4 |
| E1 exciton | T1 max-slope | joint best (joint_extended) | abs Eu error (%) | 30 | 14.1 | 4.2 | 8.44 | <1e-4 | 0.000297 |
| E1 exciton | T2 fixed-range | joint best (joint_extended) | abs Eg error (meV) | 30 | 11.2 | 1.08 | 9.63 | <1e-4 | <1e-4 |
| E1 exciton | T2 fixed-range | joint best (joint_extended) | abs Eu error (%) | 30 | 16 | 4.2 | 10.4 | <1e-4 | <1e-4 |
| E1 exciton | T3 segmented | joint best (joint_extended) | abs Eg error (meV) | 30 | 49.4 | 1.08 | 47.5 | <1e-4 | <1e-4 |
| E1 exciton | T3 segmented | joint best (joint_extended) | abs Eu error (%) | 30 | 18.1 | 4.2 | 13.8 | <1e-4 | <1e-4 |
| E2 fringes | T1 max-slope | joint best (joint_base) | abs Eg error (meV) | 30 | 68.7 | 13.5 | 54.4 | <1e-4 | <1e-4 |
| E2 fringes | T1 max-slope | joint best (joint_base) | abs Eu error (%) | 30 | 157 | 72.1 | 87.5 | <1e-4 | <1e-4 |
| E2 fringes | T2 fixed-range | joint best (joint_base) | abs Eg error (meV) | 30 | 34.8 | 13.5 | 21.3 | <1e-4 | <1e-4 |
| E2 fringes | T2 fixed-range | joint best (joint_base) | abs Eu error (%) | 30 | 234 | 72.1 | 161 | <1e-4 | <1e-4 |
| E2 fringes | T3 segmented | joint best (joint_base) | abs Eg error (meV) | 30 | 26.8 | 13.5 | 13.7 | <1e-4 | <1e-4 |
| E2 fringes | T3 segmented | joint best (joint_base) | abs Eu error (%) | 30 | 254 | 72.1 | 184 | <1e-4 | <1e-4 |
| E3 scatter | T1 max-slope | joint best (joint_extended) | abs Eg error (meV) | 30 | 87.7 | 0.878 | 87.2 | <1e-4 | <1e-4 |
| E3 scatter | T1 max-slope | joint best (joint_extended) | abs Eu error (%) | 30 | 83.2 | 3.13 | 79.2 | <1e-4 | <1e-4 |
| E3 scatter | T2 fixed-range | joint best (joint_extended) | abs Eg error (meV) | 30 | 12.7 | 0.878 | 11.4 | <1e-4 | <1e-4 |
| E3 scatter | T2 fixed-range | joint best (joint_extended) | abs Eu error (%) | 30 | 166 | 3.13 | 163 | <1e-4 | <1e-4 |
| E3 scatter | T3 segmented | joint best (joint_extended) | abs Eg error (meV) | 30 | 32.2 | 0.878 | 31.6 | <1e-4 | <1e-4 |
| E3 scatter | T3 segmented | joint best (joint_extended) | abs Eu error (%) | 30 | 134 | 3.13 | 132 | <1e-4 | <1e-4 |
| E4 indirect | T1 max-slope | joint best (joint_m2) | abs Eg error (meV) | 30 | 557 | 1.43 | 555 | <1e-4 | <1e-4 |
| E4 indirect | T1 max-slope | joint best (joint_m2) | abs Eu error (%) | 30 | 192 | 11.1 | 179 | <1e-4 | <1e-4 |
| E4 indirect | T2 fixed-range | joint best (joint_m2) | abs Eg error (meV) | 30 | 494 | 1.43 | 493 | <1e-4 | <1e-4 |
| E4 indirect | T2 fixed-range | joint best (joint_m2) | abs Eu error (%) | 30 | 155 | 11.1 | 144 | <1e-4 | <1e-4 |
| E4 indirect | T3 segmented | joint best (joint_m2) | abs Eg error (meV) | 29 | 684 | 1.43 | 681 | <1e-4 | <1e-4 |
| E4 indirect | T3 segmented | joint best (joint_m2) | abs Eu error (%) | 29 | 276 | 11.1 | 251 | <1e-4 | <1e-4 |
| E4 indirect | T1 max-slope (m = 2) | joint best (joint_m2) | abs Eg error (meV) | 30 | 73.9 | 1.43 | 72.1 | <1e-4 | <1e-4 |
| E4 indirect | T1 max-slope (m = 2) | joint best (joint_m2) | abs Eu error (%) | 12 | 982 | 11.1 | 964 | 0.000488 | 0.000488 |
| E4 indirect | T2 fixed-range (m = 2) | joint best (joint_m2) | abs Eg error (meV) | 30 | 79.4 | 1.43 | 75 | <1e-4 | <1e-4 |
| E4 indirect | T2 fixed-range (m = 2) | joint best (joint_m2) | abs Eu error (%) | 14 | 804 | 11.1 | 788 | 0.000122 | 0.000297 |
| E4 indirect | T3 segmented (m = 2) | joint best (joint_m2) | abs Eg error (meV) | 30 | 137 | 1.43 | 137 | <1e-4 | <1e-4 |
| E4 indirect | T3 segmented (m = 2) | joint best (joint_m2) | abs Eu error (%) | 29 | 353 | 11.1 | 344 | <1e-4 | <1e-4 |

## Study 8: semi-real overlap from RRUFF raw profiles (zincite R050419, galena R070325)
Mineral powders have large crystallites, so their peak widths are mostly instrumental: this study tests peak separation with real profiles (real shapes, asymmetry, Ka2, background and counting noise), not size or strain. Galena is the exception noted below: its widths vary with hkl and are about twice those of zincite. Truth: the FWHM of PbS(400) in the galena pattern alone and of ZnO(103) in the zincite pattern alone (single pseudo-Voigt + Ka2 + linear background, deviance). Overlaps: galena shifted by whole 0.01 deg steps so that the PbS(400)-ZnO(103) separation is 0.5, 1 and 2 x the mean reference FWHM; zincite binomially thinned to a 1:3 (PbS:ZnO) height ratio; counts added; rebinned to 0.02 deg by summing bin pairs; window +-2 deg. 30 replicates per separation (thinning seeds 0-29). Both models fitted with MS-TRF and CMA-ES+TRF, 15 000 evaluations, deviance; peaks matched to the truth in 2-theta order (as study 1). Recovered: both FWHM within +-5 % and positions within 0.02 deg. Misfit threshold: Monte Carlo 99th percentile of deviance/dof at the generating mean (replicate-0 free-pair fit), 2000 draws. The galena pattern is the same measured pattern in every replicate; only the zincite thinning varies, so replicates are not fully independent.

### Reference fits on the real patterns (with Monte Carlo misfit thresholds)
| phase | hkl | card | x0 | height | fwhm | eta | n | dev_red | threshold | flagged | role |
|---|---|---|---|---|---|---|---|---|---|---|---|
| galena | 111 | 26.04 | 26.03 | 859.9 | 0.1542 | 0.8694 | 50 | 1.069 | 1.755 | False | Caglioti |
| galena | 200 | 30.15 | 30.15 | 1578 | 0.1115 | 0.8485 | 50 | 1.059 | 1.74 | False | Caglioti |
| galena | 220 | 43.12 | 43.13 | 670.4 | 0.2128 | 1 | 50 | 0.9037 | 1.711 | False | Caglioti |
| galena | 311 | 51.04 | 51.04 | 432.7 | 0.2363 | 1 | 50 | 1.268 | 1.728 | False | Caglioti |
| galena | 222 | 53.48 | 53.48 | 161.3 | 0.2873 | 0.5508 | 50 | 0.9577 | 1.741 | False | Caglioti |
| galena | 400 | 62.59 | 62.59 | 138.1 | 0.2154 | 0.8235 | 80 | 0.9738 | 1.536 | False | truth |
| galena | 331 | 68.94 | 68.95 | 117.3 | 0.2969 | 1 | 50 | 0.9667 | 1.729 | False | Caglioti |
| galena | 420 | 71 | 71 | 223 | 0.2971 | 1 | 50 | 1.343 | 1.778 | False | Caglioti |
| galena | 422 | 78.99 | 78.99 | 133.8 | 0.374 | 1 | 50 | 0.7796 | 1.73 | False | Caglioti |
| galena | 511 | 84.84 | 84.83 | 79.98 | 0.3018 | 0.7597 | 50 | 0.8919 | 1.725 | False | Caglioti |
| zincite | 100 | 31.76 | 31.76 | 4234 | 0.07807 | 0.7855 | 50 | 1.777 | 1.766 | True | Caglioti |
| zincite | 002 | 34.42 | 34.43 | 1477 | 0.08555 | 0.7426 | 50 | 1.353 | 1.742 | False | Caglioti |
| zincite | 101 | 36.24 | 36.24 | 3243 | 0.08829 | 1 | 50 | 1.393 | 1.733 | False | Caglioti |
| zincite | 102 | 47.51 | 47.52 | 366.8 | 0.1421 | 0.7784 | 50 | 0.5783 | 1.735 | False | Caglioti |
| zincite | 110 | 56.54 | 56.54 | 2858 | 0.1026 | 0.8099 | 50 | 1.797 | 1.742 | True | Caglioti |
| zincite | 103 | 62.81 | 62.81 | 629.5 | 0.1476 | 1 | 80 | 1.31 | 1.545 | False | truth |
| zincite | 200 | 66.3 | 66.3 | 190.3 | 0.1445 | 0.9505 | 50 | 0.6832 | 1.759 | False | Caglioti |
| zincite | 112 | 67.88 | 67.88 | 832.4 | 0.1246 | 1 | 50 | 1.354 | 1.756 | False | Caglioti |
| zincite | 201 | 69 | 69.01 | 369.6 | 0.1675 | 0.6263 | 50 | 1.088 | 1.75 | False | Caglioti |
| zincite | 202 | 76.87 | 76.86 | 53.51 | 0.2491 | 1 | 50 | 0.9991 | 1.751 | False | Caglioti |

### Caglioti width functions per phase (from the other reflections) and their prediction at the target
| phase | U | V | W | n_reflections | target | fwhm_reference | fwhm_caglioti | caglioti_error_pct |
|---|---|---|---|---|---|---|---|---|
| galena | -0.1671 | 0.3341 | -0.05596 | 9 | 400 | 0.2154 | 0.2922 | 35.65 |
| zincite | 0.339 | -0.2819 | 0.06368 | 9 | 103 | 0.1476 | 0.1341 | -9.172 |

### Misfit thresholds for the pair fits
| sep_factor | model | n_points | dim | threshold |
|---|---|---|---|---|
| 0.5 | free pair | 200 | 11 | 1.32 |
| 0.5 | Caglioti-constrained pair | 200 | 9 | 1.3 |
| 1 | free pair | 200 | 11 | 1.33 |
| 1 | Caglioti-constrained pair | 200 | 9 | 1.31 |
| 2 | free pair | 200 | 11 | 1.32 |
| 2 | Caglioti-constrained pair | 200 | 9 | 1.3 |

### Results, better of the two optimizers per replicate (median [IQR])
| sep_factor | model | n | PbS(400) FWHM err % | ZnO(103) FWHM err % | PbS pos err (deg) | ZnO pos err (deg) | deviance/dof | recovered | flagged | threshold |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | free pair | 30 | +17.7 [+11.4, +20.2] | +4.6 [+3.3, +5.5] | 0.028 [0.022, 0.034] | 0.002 [0.001, 0.003] | 1.038 [1.002, 1.091] | 0/30 | 0/30 | 1.316 |
| 0.5 | Caglioti-constrained pair | 30 | +35.8 [+35.8, +35.8] | -9.2 [-9.2, -9.2] | 0.025 [0.023, 0.030] | 0.002 [0.001, 0.002] | 1.043 [1.001, 1.090] | 0/30 | 0/30 | 1.302 |
| 1 | free pair | 30 | -15.6 [-18.5, -14.1] | +6.5 [+4.4, +7.7] | 0.011 [0.008, 0.012] | 0.002 [0.001, 0.003] | 1.046 [0.998, 1.080] | 2/30 | 0/30 | 1.326 |
| 1 | Caglioti-constrained pair | 30 | +35.7 [+35.7, +35.7] | -9.1 [-9.1, -9.1] | 0.027 [0.026, 0.031] | 0.007 [0.006, 0.008] | 1.100 [1.064, 1.138] | 0/30 | 0/30 | 1.312 |
| 2 | free pair | 30 | +4.1 [+2.4, +6.4] | +0.7 [-0.3, +2.0] | 0.003 [0.002, 0.004] | 0.001 [0.000, 0.002] | 1.080 [1.030, 1.117] | 16/30 | 0/30 | 1.318 |
| 2 | Caglioti-constrained pair | 30 | +35.5 [+35.5, +35.5] | -9.2 [-9.2, -9.2] | 0.013 [0.012, 0.015] | 0.002 [0.001, 0.003] | 1.148 [1.072, 1.167] | 0/30 | 0/30 | 1.304 |

### Per optimizer
| sep_factor | model | method | reached_min | recovered | flagged | labels_swapped |
|---|---|---|---|---|---|---|
| 0.5 | free pair | CMA-ES+TRF | 30/30 | 0/30 | 0/30 | 15/30 |
| 0.5 | free pair | MS-TRF | 29/30 | 0/30 | 0/30 | 17/30 |
| 0.5 | Caglioti-constrained pair | CMA-ES+TRF | 30/30 | 0/30 | 0/30 | 0/30 |
| 0.5 | Caglioti-constrained pair | MS-TRF | 30/30 | 0/30 | 0/30 | 0/30 |
| 1 | free pair | CMA-ES+TRF | 30/30 | 2/30 | 0/30 | 13/30 |
| 1 | free pair | MS-TRF | 30/30 | 2/30 | 0/30 | 14/30 |
| 1 | Caglioti-constrained pair | CMA-ES+TRF | 30/30 | 0/30 | 0/30 | 0/30 |
| 1 | Caglioti-constrained pair | MS-TRF | 30/30 | 0/30 | 0/30 | 0/30 |
| 2 | free pair | CMA-ES+TRF | 29/30 | 15/30 | 1/30 | 0/30 |
| 2 | free pair | MS-TRF | 30/30 | 16/30 | 0/30 | 0/30 |
| 2 | Caglioti-constrained pair | CMA-ES+TRF | 30/30 | 0/30 | 0/30 | 0/30 |
| 2 | Caglioti-constrained pair | MS-TRF | 30/30 | 0/30 | 0/30 | 0/30 |

### Free vs Caglioti-constrained pair, absolute width errors (Wilcoxon paired by replicate, Holm)
| sep_factor | metric | n | median_free | median_constrained | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|
| 0.5 | abs PbS(400) FWHM error (%) | 30 | 17.7 | 35.8 | -18.2 | <1e-4 | <1e-4 |
| 0.5 | abs ZnO(103) FWHM error (%) | 30 | 4.71 | 9.18 | -4.47 | 0.000256 | 0.000256 |
| 1 | abs PbS(400) FWHM error (%) | 30 | 15.6 | 35.7 | -20.2 | <1e-4 | <1e-4 |
| 1 | abs ZnO(103) FWHM error (%) | 30 | 6.46 | 9.15 | -2.69 | <1e-4 | <1e-4 |
| 2 | abs PbS(400) FWHM error (%) | 30 | 4.09 | 35.5 | -31.4 | <1e-4 | <1e-4 |
| 2 | abs ZnO(103) FWHM error (%) | 30 | 1.15 | 9.16 | -8.02 | <1e-4 | <1e-4 |
