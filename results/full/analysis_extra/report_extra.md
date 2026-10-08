# Additional studies 6-8: tables

Wilcoxon signed-rank tests are two-sided and paired by seed; p_holm is Holm-corrected within each table; median_diff (effect size) is the median of the paired differences (first minus second).

## Study 6: single-peak Scherrer baseline vs whole-pattern WH
Single reflection in a +-0.8 deg window, pseudo-Voigt + Ka2 + linear background, deviance, MS-TRF, 3000 evaluations. (a) uncorrected FWHM; (b) instrument removed in quadrature with the true Caglioti function (zero in S0, S1, S3, S4). Truth: phase D (ZnO 60 nm, PbS 30 nm; ZnO(002) in S3/S5: c-axis 150 nm). 'strain-only bias' = Scherrer applied to the exact sample FWHM, i.e. the error that comes from ignoring microstrain alone (by construction).

### Signed D errors, median [IQR]
| scenario | label | n | D err (a) uncorrected % | D err (b) instrument-corrected % | strain-only bias % | (b) minus strain-only % | D_b undefined | median dev/dof |
|---|---|---|---|---|---|---|---|---|
| S0 clean | ZnO(002) | 30 | -34.0 [-34.3, -33.5] | -34.0 [-34.3, -33.5] | -33.9 [-33.9, -33.8] | -0.1 [-0.4, +0.4] | 0/30 | 1.00 |
| S0 clean | ZnO(101) | 30 | -35.3 [-36.1, -33.5] | -35.3 [-36.1, -33.5] | -35.0 [-35.0, -35.0] | -0.3 [-1.2, +1.5] | 0/30 | 0.99 |
| S0 clean | PbS(200) | 30 | -30.8 [-31.2, -30.5] | -30.8 [-31.2, -30.5] | -31.0 [-31.0, -31.0] | +0.2 [-0.2, +0.5] | 0/30 | 0.98 |
| S0 clean | PbS(400) | 30 | -67.0 [-73.5, -59.1] | -67.0 [-73.5, -59.1] | -47.3 [-47.3, -47.3] | -19.7 [-26.2, -11.7] | 0/30 | 2.38 |
| S0 clean | PbS(400) + ZnO(103) | 30 | -46.6 [-50.7, -41.2] | -46.6 [-50.7, -41.2] | -47.3 [-47.3, -47.3] | +0.7 [-3.4, +6.2] | 0/30 | 1.00 |
| S1 hump | ZnO(002) | 30 | -34.0 [-34.4, -33.6] | -34.0 [-34.4, -33.6] | -33.9 [-33.9, -33.8] | -0.1 [-0.5, +0.3] | 0/30 | 1.03 |
| S1 hump | ZnO(101) | 30 | -35.0 [-35.7, -33.7] | -35.0 [-35.7, -33.7] | -35.0 [-35.0, -35.0] | -0.0 [-0.7, +1.2] | 0/30 | 1.01 |
| S1 hump | PbS(200) | 30 | -30.9 [-31.3, -30.5] | -30.9 [-31.3, -30.5] | -31.0 [-31.0, -31.0] | +0.1 [-0.3, +0.5] | 0/30 | 0.97 |
| S1 hump | PbS(400) | 30 | -66.4 [-73.6, -58.9] | -66.4 [-73.6, -58.9] | -47.3 [-47.3, -47.3] | -19.1 [-26.2, -11.6] | 0/30 | 2.36 |
| S1 hump | PbS(400) + ZnO(103) | 30 | -47.9 [-50.5, -38.6] | -47.9 [-50.5, -38.6] | -47.3 [-47.3, -47.3] | -0.6 [-3.2, +8.7] | 0/30 | 1.00 |
| S2 instrument | ZnO(002) | 30 | -38.0 [-38.2, -37.7] | -34.0 [-34.4, -33.7] | -33.9 [-33.9, -33.8] | -0.1 [-0.5, +0.2] | 0/30 | 1.04 |
| S2 instrument | ZnO(101) | 30 | -39.1 [-39.6, -38.3] | -35.4 [-36.0, -34.5] | -35.0 [-35.0, -35.0] | -0.4 [-1.0, +0.5] | 0/30 | 1.02 |
| S2 instrument | PbS(200) | 30 | -32.2 [-32.4, -31.8] | -31.0 [-31.2, -30.6] | -31.0 [-31.0, -31.0] | +0.0 [-0.2, +0.4] | 0/30 | 0.98 |
| S2 instrument | PbS(400) | 30 | -66.6 [-73.5, -58.7] | -66.5 [-73.4, -58.4] | -47.3 [-47.3, -47.3] | -19.2 [-26.1, -11.1] | 0/30 | 2.30 |
| S2 instrument | PbS(400) + ZnO(103) | 30 | -46.8 [-51.7, -42.9] | -46.4 [-51.4, -42.3] | -47.3 [-47.3, -47.3] | +1.0 [-4.0, +5.0] | 0/30 | 1.02 |
| S3 anisotropy | ZnO(002) | 30 | -56.2 [-56.8, -55.7] | -56.2 [-56.8, -55.7] | -56.1 [-56.2, -56.1] | -0.1 [-0.7, +0.5] | 0/30 | 1.03 |
| S3 anisotropy | ZnO(101) | 30 | -35.5 [-36.3, -34.4] | -35.5 [-36.3, -34.4] | -35.0 [-35.0, -35.0] | -0.5 [-1.2, +0.5] | 0/30 | 1.00 |
| S3 anisotropy | PbS(200) | 30 | -30.9 [-31.4, -30.6] | -30.9 [-31.4, -30.6] | -31.0 [-31.0, -31.0] | +0.0 [-0.4, +0.5] | 0/30 | 0.98 |
| S3 anisotropy | PbS(400) | 30 | -67.6 [-73.5, -59.7] | -67.6 [-73.5, -59.7] | -47.3 [-47.3, -47.3] | -20.3 [-26.2, -12.4] | 0/30 | 2.38 |
| S3 anisotropy | PbS(400) + ZnO(103) | 30 | -47.4 [-52.6, -40.2] | -47.4 [-52.6, -40.2] | -47.3 [-47.3, -47.3] | -0.1 [-5.3, +7.1] | 0/30 | 1.02 |
| S4 asymmetry | ZnO(002) | 30 | -34.5 [-34.9, -34.0] | -34.5 [-34.9, -34.0] | -33.9 [-33.9, -33.8] | -0.6 [-1.0, -0.1] | 0/30 | 4.51 |
| S4 asymmetry | ZnO(101) | 30 | -36.0 [-36.8, -34.7] | -36.0 [-36.8, -34.7] | -35.0 [-35.0, -35.0] | -1.0 [-1.7, +0.3] | 0/30 | 1.54 |
| S4 asymmetry | PbS(200) | 30 | -31.1 [-31.3, -30.6] | -31.1 [-31.3, -30.6] | -31.0 [-31.0, -31.0] | -0.1 [-0.4, +0.5] | 0/30 | 6.27 |
| S4 asymmetry | PbS(400) | 30 | -67.9 [-74.9, -58.9] | -67.9 [-74.9, -58.9] | -47.3 [-47.3, -47.3] | -20.6 [-27.6, -11.6] | 0/30 | 2.36 |
| S4 asymmetry | PbS(400) + ZnO(103) | 30 | -51.0 [-57.3, -46.8] | -51.0 [-57.3, -46.8] | -47.3 [-47.3, -47.3] | -3.7 [-10.0, +0.6] | 0/30 | 1.02 |
| S5 combined | ZnO(002) | 30 | -63.1 [-63.4, -62.6] | -57.2 [-57.7, -56.4] | -56.1 [-56.2, -56.1] | -1.0 [-1.5, -0.3] | 0/30 | 3.28 |
| S5 combined | ZnO(101) | 30 | -39.3 [-39.9, -38.4] | -35.6 [-36.3, -34.6] | -35.0 [-35.0, -35.0] | -0.6 [-1.3, +0.4] | 0/30 | 1.61 |
| S5 combined | PbS(200) | 30 | -32.1 [-32.5, -31.8] | -30.9 [-31.3, -30.6] | -31.0 [-31.0, -31.0] | +0.1 [-0.3, +0.4] | 0/30 | 5.95 |
| S5 combined | PbS(400) | 30 | -67.1 [-74.5, -59.0] | -67.0 [-74.5, -58.8] | -47.3 [-47.3, -47.3] | -19.7 [-27.2, -11.4] | 0/30 | 2.29 |
| S5 combined | PbS(400) + ZnO(103) | 30 | -50.6 [-54.2, -44.5] | -51.0 [-54.3, -46.8] | -47.3 [-47.3, -47.3] | -3.7 [-7.0, +0.5] | 2/30 | 1.01 |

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
| S0 clean | WH best | 30 | -0.3 [-3.2, +5.0] | -0.3 [-3.2, +5.0] | +0.3 [-1.7, +2.1] |
| S0 clean | WH naive | 30 | -0.3 [-3.2, +5.0] | -0.3 [-3.2, +5.0] | +0.3 [-1.7, +2.1] |
| S1 hump | WH best | 30 | -0.2 [-2.4, +3.5] | -0.2 [-2.4, +3.5] | -1.9 [-3.3, -0.6] |
| S1 hump | WH naive | 30 | +4.6 [+1.2, +10.1] | +4.6 [+1.2, +10.1] | -8.9 [-9.9, -6.9] |
| S2 instrument | WH best | 30 | +0.5 [-3.4, +2.5] | +0.5 [-3.4, +2.5] | +0.5 [-1.7, +1.8] |
| S2 instrument | WH naive | 30 | -11.4 [-14.4, -9.9] | -11.4 [-14.4, -9.9] | -3.0 [-5.1, -1.9] |
| S3 anisotropy | WH best | 30 | -0.5 [-4.3, +5.3] | +5.2 [-8.4, +19.6] | +0.4 [-1.3, +1.8] |
| S3 anisotropy | WH naive | 30 | +733.3 [+713.9, +733.3] | +733.3 [+713.9, +733.3] | -0.3 [-1.8, +1.3] |
| S4 asymmetry | WH best | 30 | -0.9 [-2.6, +3.3] | -0.9 [-2.6, +3.3] | -0.6 [-1.7, +1.3] |
| S4 asymmetry | WH naive | 30 | -0.9 [-2.6, +3.3] | -0.9 [-2.6, +3.3] | -0.6 [-1.7, +1.3] |
| S5 combined | WH best | 30 | +5.2 [-0.8, +9.7] | -10.9 [-17.6, +10.8] | -1.6 [-3.5, +0.4] |
| S5 combined | WH naive | 30 | +481.5 [+377.2, +720.9] | +481.5 [+377.2, +720.9] | -14.6 [-16.1, -13.3] |

### Scherrer vs WH, absolute % errors (Wilcoxon paired by seed, Holm across the table)
| scenario | reflection | scherrer | wh_model | n | median_abs_scherrer | median_abs_wh | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|---|---|
| S0 clean | ZnO(002) | a | naive | 30 | 34 | 4.73 | 29.9 | <1e-4 | <1e-4 |
| S0 clean | ZnO(002) | b | naive | 30 | 34 | 4.73 | 29.9 | <1e-4 | <1e-4 |
| S0 clean | ZnO(101) | a | naive | 30 | 35.3 | 4.73 | 30.2 | <1e-4 | <1e-4 |
| S0 clean | ZnO(101) | b | naive | 30 | 35.3 | 4.73 | 30.2 | <1e-4 | <1e-4 |
| S0 clean | PbS(200) | a | naive | 30 | 30.8 | 1.87 | 29.2 | <1e-4 | <1e-4 |
| S0 clean | PbS(200) | b | naive | 30 | 30.8 | 1.87 | 29.2 | <1e-4 | <1e-4 |
| S0 clean | PbS(400) | a | naive | 30 | 67 | 1.87 | 62.4 | <1e-4 | <1e-4 |
| S0 clean | PbS(400) | b | naive | 30 | 67 | 1.87 | 62.4 | <1e-4 | <1e-4 |
| S0 clean | PbS(400) + ZnO(103) | a | naive | 30 | 46.6 | 1.87 | 44.1 | <1e-4 | <1e-4 |
| S0 clean | PbS(400) + ZnO(103) | b | naive | 30 | 46.6 | 1.87 | 44.1 | <1e-4 | <1e-4 |
| S1 hump | ZnO(002) | a | remedy | 30 | 34 | 3.39 | 30.7 | <1e-4 | <1e-4 |
| S1 hump | ZnO(002) | b | remedy | 30 | 34 | 3.39 | 30.7 | <1e-4 | <1e-4 |
| S1 hump | ZnO(101) | a | remedy | 30 | 35 | 3.39 | 31.2 | <1e-4 | <1e-4 |
| S1 hump | ZnO(101) | b | remedy | 30 | 35 | 3.39 | 31.2 | <1e-4 | <1e-4 |
| S1 hump | PbS(200) | a | remedy | 30 | 30.9 | 1.89 | 29 | <1e-4 | <1e-4 |
| S1 hump | PbS(200) | b | remedy | 30 | 30.9 | 1.89 | 29 | <1e-4 | <1e-4 |
| S1 hump | PbS(400) | a | remedy | 30 | 66.4 | 1.89 | 62.7 | <1e-4 | <1e-4 |
| S1 hump | PbS(400) | b | remedy | 30 | 66.4 | 1.89 | 62.7 | <1e-4 | <1e-4 |
| S1 hump | PbS(400) + ZnO(103) | a | remedy | 30 | 47.9 | 1.89 | 45.4 | <1e-4 | <1e-4 |
| S1 hump | PbS(400) + ZnO(103) | b | remedy | 30 | 47.9 | 1.89 | 45.4 | <1e-4 | <1e-4 |
| S2 instrument | ZnO(002) | a | remedy | 30 | 38 | 3.32 | 34.9 | <1e-4 | <1e-4 |
| S2 instrument | ZnO(002) | b | remedy | 30 | 34 | 3.32 | 31 | <1e-4 | <1e-4 |
| S2 instrument | ZnO(101) | a | remedy | 30 | 39.1 | 3.32 | 35.7 | <1e-4 | <1e-4 |
| S2 instrument | ZnO(101) | b | remedy | 30 | 35.4 | 3.32 | 31.9 | <1e-4 | <1e-4 |
| S2 instrument | PbS(200) | a | remedy | 30 | 32.2 | 1.84 | 30.4 | <1e-4 | <1e-4 |
| S2 instrument | PbS(200) | b | remedy | 30 | 31 | 1.84 | 29.1 | <1e-4 | <1e-4 |
| S2 instrument | PbS(400) | a | remedy | 30 | 66.6 | 1.84 | 63.4 | <1e-4 | <1e-4 |
| S2 instrument | PbS(400) | b | remedy | 30 | 66.5 | 1.84 | 63.2 | <1e-4 | <1e-4 |
| S2 instrument | PbS(400) + ZnO(103) | a | remedy | 30 | 46.8 | 1.84 | 44.8 | <1e-4 | <1e-4 |
| S2 instrument | PbS(400) + ZnO(103) | b | remedy | 30 | 46.4 | 1.84 | 44.3 | <1e-4 | <1e-4 |
| S3 anisotropy | ZnO(002) | a | remedy | 30 | 56.2 | 12.7 | 43.9 | <1e-4 | <1e-4 |
| S3 anisotropy | ZnO(002) | b | remedy | 30 | 56.2 | 12.7 | 43.9 | <1e-4 | <1e-4 |
| S3 anisotropy | ZnO(101) | a | remedy | 30 | 35.5 | 4.46 | 31 | <1e-4 | <1e-4 |
| S3 anisotropy | ZnO(101) | b | remedy | 30 | 35.5 | 4.46 | 31 | <1e-4 | <1e-4 |
| S3 anisotropy | PbS(200) | a | remedy | 30 | 30.9 | 1.78 | 29.2 | <1e-4 | <1e-4 |
| S3 anisotropy | PbS(200) | b | remedy | 30 | 30.9 | 1.78 | 29.2 | <1e-4 | <1e-4 |
| S3 anisotropy | PbS(400) | a | remedy | 30 | 67.6 | 1.78 | 64.5 | <1e-4 | <1e-4 |
| S3 anisotropy | PbS(400) | b | remedy | 30 | 67.6 | 1.78 | 64.5 | <1e-4 | <1e-4 |
| S3 anisotropy | PbS(400) + ZnO(103) | a | remedy | 30 | 47.4 | 1.78 | 44.1 | <1e-4 | <1e-4 |
| S3 anisotropy | PbS(400) + ZnO(103) | b | remedy | 30 | 47.4 | 1.78 | 44.1 | <1e-4 | <1e-4 |
| S4 asymmetry | ZnO(002) | a | naive | 30 | 34.5 | 2.68 | 31.4 | <1e-4 | <1e-4 |
| S4 asymmetry | ZnO(002) | b | naive | 30 | 34.5 | 2.68 | 31.4 | <1e-4 | <1e-4 |
| S4 asymmetry | ZnO(101) | a | naive | 30 | 36 | 2.68 | 32.2 | <1e-4 | <1e-4 |
| S4 asymmetry | ZnO(101) | b | naive | 30 | 36 | 2.68 | 32.2 | <1e-4 | <1e-4 |
| S4 asymmetry | PbS(200) | a | naive | 30 | 31.1 | 1.71 | 29.5 | <1e-4 | <1e-4 |
| S4 asymmetry | PbS(200) | b | naive | 30 | 31.1 | 1.71 | 29.5 | <1e-4 | <1e-4 |
| S4 asymmetry | PbS(400) | a | naive | 30 | 67.9 | 1.71 | 65.8 | <1e-4 | <1e-4 |
| S4 asymmetry | PbS(400) | b | naive | 30 | 67.9 | 1.71 | 65.8 | <1e-4 | <1e-4 |
| S4 asymmetry | PbS(400) + ZnO(103) | a | naive | 30 | 51.3 | 1.71 | 48.5 | <1e-4 | <1e-4 |
| S4 asymmetry | PbS(400) + ZnO(103) | b | naive | 30 | 51.3 | 1.71 | 48.5 | <1e-4 | <1e-4 |
| S5 combined | ZnO(002) | a | remedy | 30 | 63.1 | 16.5 | 46.4 | <1e-4 | <1e-4 |
| S5 combined | ZnO(002) | b | remedy | 30 | 57.2 | 16.5 | 40.5 | <1e-4 | <1e-4 |
| S5 combined | ZnO(101) | a | remedy | 30 | 39.3 | 5.24 | 33.8 | <1e-4 | <1e-4 |
| S5 combined | ZnO(101) | b | remedy | 30 | 35.6 | 5.24 | 30 | <1e-4 | <1e-4 |
| S5 combined | PbS(200) | a | remedy | 30 | 32.1 | 1.89 | 29.6 | <1e-4 | <1e-4 |
| S5 combined | PbS(200) | b | remedy | 30 | 30.9 | 1.89 | 28.4 | <1e-4 | <1e-4 |
| S5 combined | PbS(400) | a | remedy | 30 | 67.1 | 1.89 | 64 | <1e-4 | <1e-4 |
| S5 combined | PbS(400) | b | remedy | 30 | 67 | 1.89 | 63.9 | <1e-4 | <1e-4 |
| S5 combined | PbS(400) + ZnO(103) | a | remedy | 30 | 51.6 | 1.89 | 49.6 | <1e-4 | <1e-4 |
| S5 combined | PbS(400) + ZnO(103) | b | remedy | 28 | 51.2 | 1.89 | 49.3 | <1e-4 | <1e-4 |

## Study 7: further Tauc conventions vs the joint fit
T1 = the existing max-slope tangent (unchanged; it reproduces the study-3/5 tangent values exactly). T2 = fixed-range: straight line through the Tauc points between 20 % and 70 % of the value at the highest energy, after subtracting the spectrum minimum. T3 = segmented with baseline: Savitzky-Golay smoothing (window 11, order 2), recursive split into linear segments (R^2 >= 0.990; split at the point farthest from the end-to-end chord; segments shorter than 10 points are not split further), steepest segment with >= 10 points as the Tauc line, the segment just below it as baseline, Eg at their crossing (x-intercept without a baseline). **T2 and T3 are our own implementations inspired by Suram et al. (2016) and Makula et al. (2018), not reproductions of their procedures.** Urbach energy for every convention: the existing ln(alpha) window relative to that convention's own Eg. m = 1/2 except E4, where each convention is run with m = 1/2 and m = 2.

### Errors, median [IQR]
| condition | method | n | Eg err (meV) | |Eg err| (meV) | Eu err (%) | Eg defined | Eu defined |
|---|---|---|---|---|---|---|---|
| Eu 30 meV | T1 max-slope | 30 | +0.4 [-14.1, +18.5] | 17.9 [6.3, 37.7] | +998.8 [+727.1, +2017.3] | 30/30 | 28/30 |
| Eu 30 meV | T2 fixed-range | 30 | -13.7 [-16.4, -10.8] | 13.7 [10.8, 16.4] | +1965.9 [+1303.3, +3551.9] | 30/30 | 25/30 |
| Eu 30 meV | T3 segmented | 30 | -9.6 [-10.8, -8.9] | 9.6 [8.9, 10.8] | +1909.5 [+1231.6, +4486.1] | 30/30 | 27/30 |
| Eu 30 meV | joint best (MS-TRF) | 30 | -0.0 [-0.8, +0.7] | 0.8 [0.4, 1.2] | -1.4 [-4.6, +3.4] | 30/30 | 30/30 |
| Eu 80 meV | T1 max-slope | 30 | +0.4 [-14.1, +18.5] | 17.9 [6.3, 37.7] | +85.0 [+67.1, +113.9] | 30/30 | 30/30 |
| Eu 80 meV | T2 fixed-range | 30 | -12.9 [-15.7, -10.8] | 12.9 [10.8, 15.7] | +108.6 [+78.5, +133.0] | 30/30 | 30/30 |
| Eu 80 meV | T3 segmented | 30 | +5.1 [+3.3, +7.8] | 5.1 [3.3, 7.8] | +84.6 [+67.7, +104.6] | 30/30 | 30/30 |
| Eu 80 meV | joint best (MS-TRF) | 30 | +0.1 [-1.2, +1.0] | 1.1 [0.3, 1.4] | -0.3 [-1.6, +1.1] | 30/30 | 30/30 |
| Eu 150 meV | T1 max-slope | 30 | +0.4 [-14.1, +18.5] | 17.9 [6.3, 37.7] | +24.6 [+17.2, +33.0] | 30/30 | 30/30 |
| Eu 150 meV | T2 fixed-range | 30 | -11.9 [-14.0, -10.0] | 11.9 [10.0, 14.0] | +30.6 [+18.2, +39.4] | 30/30 | 30/30 |
| Eu 150 meV | T3 segmented | 30 | +27.6 [+23.2, +29.7] | 27.6 [23.2, 29.7] | +21.6 [+15.2, +29.0] | 30/30 | 30/30 |
| Eu 150 meV | joint best (MS-TRF) | 30 | +0.2 [-1.3, +0.7] | 1.3 [0.3, 1.8] | +0.1 [-0.7, +0.6] | 30/30 | 30/30 |
| E0 clean | T1 max-slope | 30 | +0.4 [-14.1, +18.5] | 17.9 [6.3, 37.7] | +85.0 [+67.1, +113.9] | 30/30 | 30/30 |
| E0 clean | T2 fixed-range | 30 | -12.9 [-15.7, -10.8] | 12.9 [10.8, 15.7] | +108.6 [+78.5, +133.0] | 30/30 | 30/30 |
| E0 clean | T3 segmented | 30 | +5.1 [+3.3, +7.8] | 5.1 [3.3, 7.8] | +84.6 [+67.7, +104.6] | 30/30 | 30/30 |
| E0 clean | joint base (joint_base) | 30 | +0.1 [-1.2, +1.0] | 1.1 [0.3, 1.4] | -0.3 [-1.6, +1.1] | 30/30 | 30/30 |
| E0 clean | joint best (joint_base) | 30 | +0.1 [-1.2, +1.0] | 1.1 [0.3, 1.4] | -0.3 [-1.6, +1.1] | 30/30 | 30/30 |
| E1 exciton | T1 max-slope | 30 | +0.3 [-24.5, +18.5] | 22.7 [6.9, 43.4] | +0.8 [-12.0, +34.1] | 30/30 | 30/30 |
| E1 exciton | T2 fixed-range | 30 | -12.9 [-15.7, -10.8] | 12.9 [10.8, 15.7] | +16.3 [+9.3, +23.7] | 30/30 | 30/30 |
| E1 exciton | T3 segmented | 30 | +48.8 [+47.6, +53.0] | 48.8 [47.6, 53.0] | -16.6 [-18.1, -12.4] | 30/30 | 30/30 |
| E1 exciton | joint base (joint_base) | 30 | -46.3 [-54.5, -42.8] | 46.3 [42.8, 54.5] | +58.4 [+43.4, +68.6] | 30/30 | 30/30 |
| E1 exciton | joint best (joint_extended) | 30 | +0.1 [-0.9, +1.2] | 1.0 [0.5, 1.8] | -0.7 [-4.2, +3.8] | 30/30 | 30/30 |
| E2 fringes | T1 max-slope | 30 | +53.6 [+48.4, +65.3] | 53.6 [48.4, 65.3] | +200.3 [+171.6, +219.1] | 30/30 | 30/30 |
| E2 fringes | T2 fixed-range | 30 | +30.8 [+27.2, +35.0] | 30.8 [27.2, 35.0] | +249.0 [+227.5, +278.1] | 30/30 | 30/30 |
| E2 fringes | T3 segmented | 30 | +26.8 [+23.6, +29.5] | 26.8 [23.6, 29.5] | +258.7 [+251.5, +283.8] | 30/30 | 30/30 |
| E2 fringes | joint base (joint_base) | 30 | +13.4 [+12.0, +14.2] | 13.4 [12.0, 14.2] | +71.7 [+70.0, +72.6] | 30/30 | 30/30 |
| E2 fringes | joint best (joint_base) | 30 | +13.4 [+12.0, +14.2] | 13.4 [12.0, 14.2] | +71.7 [+70.0, +72.6] | 30/30 | 30/30 |
| E3 scatter | T1 max-slope | 30 | +105.3 [+79.2, +116.6] | 105.3 [79.2, 116.6] | +78.2 [+68.2, +97.8] | 30/30 | 30/30 |
| E3 scatter | T2 fixed-range | 30 | +11.0 [+6.8, +13.0] | 11.0 [6.8, 13.0] | +173.1 [+152.5, +182.2] | 30/30 | 30/30 |
| E3 scatter | T3 segmented | 30 | +33.5 [+28.6, +36.7] | 33.5 [28.6, 36.7] | +149.4 [+128.0, +158.3] | 30/30 | 30/30 |
| E3 scatter | joint base (joint_base) | 30 | +8.2 [+7.0, +9.0] | 8.2 [7.0, 9.0] | +63.5 [+62.2, +64.4] | 30/30 | 30/30 |
| E3 scatter | joint best (joint_extended) | 30 | -0.0 [-0.9, +0.9] | 0.9 [0.3, 1.3] | +0.6 [-1.5, +2.2] | 30/30 | 30/30 |
| E4 indirect | T1 max-slope | 30 | +555.1 [+550.9, +558.4] | 555.1 [550.9, 558.4] | +193.2 [+188.9, +203.1] | 30/30 | 30/30 |
| E4 indirect | T1 max-slope (m = 2) | 30 | -87.4 [-222.8, -62.6] | 87.4 [62.6, 222.8] | +1090.9 [+436.2, +2395.5] | 30/30 | 11/30 |
| E4 indirect | T2 fixed-range | 30 | +494.7 [+492.3, +499.4] | 494.7 [492.3, 499.4] | +159.2 [+155.0, +161.7] | 30/30 | 30/30 |
| E4 indirect | T2 fixed-range (m = 2) | 30 | -67.6 [-83.8, -62.7] | 67.6 [62.7, 83.8] | +1079.3 [+434.5, +1840.4] | 30/30 | 12/30 |
| E4 indirect | T3 segmented | 30 | +653.8 [+550.7, +677.4] | 653.8 [550.7, 677.4] | +255.6 [+185.6, +273.3] | 30/30 | 30/30 |
| E4 indirect | T3 segmented (m = 2) | 30 | +132.3 [+108.9, +142.6] | 132.3 [108.9, 142.6] | +344.7 [+293.4, +597.4] | 30/30 | 29/30 |
| E4 indirect | joint base (joint_m0.5) | 30 | +499.2 [+494.8, +501.3] | 499.2 [494.8, 501.3] | +188.3 [+184.9, +192.8] | 30/30 | 30/30 |
| E4 indirect | joint best (joint_m2) | 30 | -0.3 [-2.0, +2.1] | 2.2 [1.0, 3.6] | +1.2 [-18.6, +11.4] | 30/30 | 30/30 |

### T2 points used and T3 segmentation (medians)
| condition | m | T2 median points | baseline_used | median_segments | median_tauc_points |
|---|---|---|---|---|---|
| Eu 30 meV | 0.5 | 41 | 30/30 | 21 | 81 |
| Eu 80 meV | 0.5 | 41 | 30/30 | 21 | 79 |
| Eu 150 meV | 0.5 | 40 | 30/30 | 20 | 78 |
| E0 clean | 0.5 | 41 | 30/30 | 21 | 79 |
| E1 exciton | 0.5 | 41 | 30/30 | 21 | 74 |
| E2 fringes | 0.5 | 36 | 30/30 | 20 | 79 |
| E3 scatter | 0.5 | 42 | 30/30 | 20 | 79 |
| E4 indirect | 0.5 | 18 | 30/30 | 29 | 13 |
| E4 indirect | 2 | 46 | 30/30 | 23 | 68.5 |

### Each convention vs the joint fit (absolute errors; Wilcoxon paired by seed, Holm across the table)
| condition | convention | vs | metric | n | median_convention | median_joint | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|---|---|
| Eu 30 meV | T1 max-slope | joint best (MS-TRF) | abs Eg error (meV) | 30 | 17.9 | 0.789 | 16.7 | <1e-4 | <1e-4 |
| Eu 30 meV | T1 max-slope | joint best (MS-TRF) | abs Eu error (%) | 28 | 999 | 4.17 | 994 | <1e-4 | <1e-4 |
| Eu 30 meV | T2 fixed-range | joint best (MS-TRF) | abs Eg error (meV) | 30 | 13.7 | 0.789 | 12.9 | <1e-4 | <1e-4 |
| Eu 30 meV | T2 fixed-range | joint best (MS-TRF) | abs Eu error (%) | 25 | 1.97e+03 | 4.17 | 1.96e+03 | <1e-4 | <1e-4 |
| Eu 30 meV | T3 segmented | joint best (MS-TRF) | abs Eg error (meV) | 30 | 9.57 | 0.789 | 8.96 | <1e-4 | <1e-4 |
| Eu 30 meV | T3 segmented | joint best (MS-TRF) | abs Eu error (%) | 27 | 1.91e+03 | 4.17 | 1.91e+03 | <1e-4 | <1e-4 |
| Eu 80 meV | T1 max-slope | joint best (MS-TRF) | abs Eg error (meV) | 30 | 17.9 | 1.12 | 16.7 | <1e-4 | <1e-4 |
| Eu 80 meV | T1 max-slope | joint best (MS-TRF) | abs Eu error (%) | 30 | 85 | 1.24 | 84.3 | <1e-4 | <1e-4 |
| Eu 80 meV | T2 fixed-range | joint best (MS-TRF) | abs Eg error (meV) | 30 | 12.9 | 1.12 | 11.7 | <1e-4 | <1e-4 |
| Eu 80 meV | T2 fixed-range | joint best (MS-TRF) | abs Eu error (%) | 30 | 109 | 1.24 | 108 | <1e-4 | <1e-4 |
| Eu 80 meV | T3 segmented | joint best (MS-TRF) | abs Eg error (meV) | 30 | 5.14 | 1.12 | 4.53 | <1e-4 | <1e-4 |
| Eu 80 meV | T3 segmented | joint best (MS-TRF) | abs Eu error (%) | 30 | 84.6 | 1.24 | 84 | <1e-4 | <1e-4 |
| Eu 150 meV | T1 max-slope | joint best (MS-TRF) | abs Eg error (meV) | 30 | 17.9 | 1.32 | 16.5 | <1e-4 | <1e-4 |
| Eu 150 meV | T1 max-slope | joint best (MS-TRF) | abs Eu error (%) | 30 | 24.6 | 0.707 | 22.8 | <1e-4 | <1e-4 |
| Eu 150 meV | T2 fixed-range | joint best (MS-TRF) | abs Eg error (meV) | 30 | 11.9 | 1.32 | 10.6 | <1e-4 | <1e-4 |
| Eu 150 meV | T2 fixed-range | joint best (MS-TRF) | abs Eu error (%) | 30 | 30.6 | 0.707 | 28.8 | <1e-4 | <1e-4 |
| Eu 150 meV | T3 segmented | joint best (MS-TRF) | abs Eg error (meV) | 30 | 27.6 | 1.32 | 26 | <1e-4 | <1e-4 |
| Eu 150 meV | T3 segmented | joint best (MS-TRF) | abs Eu error (%) | 30 | 21.6 | 0.707 | 20.9 | <1e-4 | <1e-4 |
| E0 clean | T1 max-slope | joint best (joint_base) | abs Eg error (meV) | 30 | 17.9 | 1.12 | 16.7 | <1e-4 | <1e-4 |
| E0 clean | T1 max-slope | joint best (joint_base) | abs Eu error (%) | 30 | 85 | 1.24 | 84.3 | <1e-4 | <1e-4 |
| E0 clean | T2 fixed-range | joint best (joint_base) | abs Eg error (meV) | 30 | 12.9 | 1.12 | 11.7 | <1e-4 | <1e-4 |
| E0 clean | T2 fixed-range | joint best (joint_base) | abs Eu error (%) | 30 | 109 | 1.24 | 108 | <1e-4 | <1e-4 |
| E0 clean | T3 segmented | joint best (joint_base) | abs Eg error (meV) | 30 | 5.14 | 1.12 | 4.53 | <1e-4 | <1e-4 |
| E0 clean | T3 segmented | joint best (joint_base) | abs Eu error (%) | 30 | 84.6 | 1.24 | 84 | <1e-4 | <1e-4 |
| E1 exciton | T1 max-slope | joint best (joint_extended) | abs Eg error (meV) | 30 | 22.7 | 1.03 | 21.2 | <1e-4 | <1e-4 |
| E1 exciton | T1 max-slope | joint best (joint_extended) | abs Eu error (%) | 30 | 17.7 | 4.02 | 13.8 | <1e-4 | <1e-4 |
| E1 exciton | T2 fixed-range | joint best (joint_extended) | abs Eg error (meV) | 30 | 12.9 | 1.03 | 11.6 | <1e-4 | <1e-4 |
| E1 exciton | T2 fixed-range | joint best (joint_extended) | abs Eu error (%) | 30 | 17.9 | 4.02 | 13.9 | <1e-4 | <1e-4 |
| E1 exciton | T3 segmented | joint best (joint_extended) | abs Eg error (meV) | 30 | 48.8 | 1.03 | 48 | <1e-4 | <1e-4 |
| E1 exciton | T3 segmented | joint best (joint_extended) | abs Eu error (%) | 30 | 16.6 | 4.02 | 13 | <1e-4 | <1e-4 |
| E2 fringes | T1 max-slope | joint best (joint_base) | abs Eg error (meV) | 30 | 53.6 | 13.4 | 41.2 | <1e-4 | <1e-4 |
| E2 fringes | T1 max-slope | joint best (joint_base) | abs Eu error (%) | 30 | 200 | 71.7 | 125 | <1e-4 | <1e-4 |
| E2 fringes | T2 fixed-range | joint best (joint_base) | abs Eg error (meV) | 30 | 30.8 | 13.4 | 18.7 | <1e-4 | <1e-4 |
| E2 fringes | T2 fixed-range | joint best (joint_base) | abs Eu error (%) | 30 | 249 | 71.7 | 175 | <1e-4 | <1e-4 |
| E2 fringes | T3 segmented | joint best (joint_base) | abs Eg error (meV) | 30 | 26.8 | 13.4 | 13.6 | <1e-4 | <1e-4 |
| E2 fringes | T3 segmented | joint best (joint_base) | abs Eu error (%) | 30 | 259 | 71.7 | 186 | <1e-4 | <1e-4 |
| E3 scatter | T1 max-slope | joint best (joint_extended) | abs Eg error (meV) | 30 | 105 | 0.903 | 104 | <1e-4 | <1e-4 |
| E3 scatter | T1 max-slope | joint best (joint_extended) | abs Eu error (%) | 30 | 78.2 | 2.1 | 75.8 | <1e-4 | <1e-4 |
| E3 scatter | T2 fixed-range | joint best (joint_extended) | abs Eg error (meV) | 30 | 11 | 0.903 | 10.2 | <1e-4 | <1e-4 |
| E3 scatter | T2 fixed-range | joint best (joint_extended) | abs Eu error (%) | 30 | 173 | 2.1 | 169 | <1e-4 | <1e-4 |
| E3 scatter | T3 segmented | joint best (joint_extended) | abs Eg error (meV) | 30 | 33.5 | 0.903 | 32.3 | <1e-4 | <1e-4 |
| E3 scatter | T3 segmented | joint best (joint_extended) | abs Eu error (%) | 30 | 149 | 2.1 | 147 | <1e-4 | <1e-4 |
| E4 indirect | T1 max-slope | joint best (joint_m2) | abs Eg error (meV) | 30 | 555 | 2.17 | 553 | <1e-4 | <1e-4 |
| E4 indirect | T1 max-slope | joint best (joint_m2) | abs Eu error (%) | 30 | 193 | 14.8 | 179 | <1e-4 | <1e-4 |
| E4 indirect | T2 fixed-range | joint best (joint_m2) | abs Eg error (meV) | 30 | 495 | 2.17 | 492 | <1e-4 | <1e-4 |
| E4 indirect | T2 fixed-range | joint best (joint_m2) | abs Eu error (%) | 30 | 159 | 14.8 | 142 | <1e-4 | <1e-4 |
| E4 indirect | T3 segmented | joint best (joint_m2) | abs Eg error (meV) | 30 | 654 | 2.17 | 650 | <1e-4 | <1e-4 |
| E4 indirect | T3 segmented | joint best (joint_m2) | abs Eu error (%) | 30 | 256 | 14.8 | 234 | <1e-4 | <1e-4 |
| E4 indirect | T1 max-slope (m = 2) | joint best (joint_m2) | abs Eg error (meV) | 30 | 87.4 | 2.17 | 86.1 | <1e-4 | <1e-4 |
| E4 indirect | T1 max-slope (m = 2) | joint best (joint_m2) | abs Eu error (%) | 11 | 1.09e+03 | 14.8 | 1.09e+03 | 0.000977 | 0.000977 |
| E4 indirect | T2 fixed-range (m = 2) | joint best (joint_m2) | abs Eg error (meV) | 30 | 67.6 | 2.17 | 66.6 | <1e-4 | <1e-4 |
| E4 indirect | T2 fixed-range (m = 2) | joint best (joint_m2) | abs Eu error (%) | 12 | 1.08e+03 | 14.8 | 1.05e+03 | 0.000488 | 0.000977 |
| E4 indirect | T3 segmented (m = 2) | joint best (joint_m2) | abs Eg error (meV) | 30 | 132 | 2.17 | 129 | <1e-4 | <1e-4 |
| E4 indirect | T3 segmented (m = 2) | joint best (joint_m2) | abs Eu error (%) | 29 | 345 | 14.8 | 326 | <1e-4 | <1e-4 |

## Study 8: semi-real overlap from RRUFF raw profiles (zincite R050419, galena R070325)
Mineral powders have large crystallites, so their peak widths are mostly instrumental: this study tests peak separation with real profiles (real shapes, asymmetry, Ka2, background and counting noise), not size or strain. Galena is the exception noted below: its widths vary with hkl and are about twice those of zincite. Truth: the FWHM of PbS(400) in the galena pattern alone and of ZnO(103) in the zincite pattern alone (single pseudo-Voigt + Ka2 + linear background, deviance). Overlaps: galena shifted by whole 0.01 deg steps so that the PbS(400)-ZnO(103) separation is 0.5, 1 and 2 x the mean reference FWHM; zincite binomially thinned to a 1:3 (PbS:ZnO) height ratio; counts added; rebinned to 0.02 deg by summing bin pairs; window +-2 deg. 30 replicates per separation (thinning seeds 0-29). Both models fitted with MS-TRF and CMA-ES+TRF, 15 000 evaluations, deviance; peaks matched to the truth in 2-theta order (as study 1). Recovered: both FWHM within +-5 % and positions within 0.02 deg. Misfit threshold: Monte Carlo 99th percentile of deviance/dof at the generating mean (replicate-0 free-pair fit), 2000 draws. The galena pattern is the same measured pattern in every replicate; only the zincite thinning varies, so replicates are not fully independent.

### Reference fits on the real patterns (with Monte Carlo misfit thresholds)
| phase | hkl | card | x0 | height | fwhm | eta | n | dev_red | threshold | flagged | role |
|---|---|---|---|---|---|---|---|---|---|---|---|
| galena | 111 | 26.04 | 26.03 | 859.9 | 0.1542 | 0.8694 | 50 | 1.069 | 1.734 | False | Caglioti |
| galena | 200 | 30.15 | 30.15 | 1578 | 0.1115 | 0.8485 | 50 | 1.059 | 1.713 | False | Caglioti |
| galena | 220 | 43.12 | 43.13 | 670.4 | 0.2128 | 1 | 50 | 0.9037 | 1.734 | False | Caglioti |
| galena | 311 | 51.04 | 51.04 | 432.7 | 0.2363 | 1 | 50 | 1.268 | 1.734 | False | Caglioti |
| galena | 222 | 53.48 | 53.48 | 161.3 | 0.2873 | 0.5508 | 50 | 0.9577 | 1.677 | False | Caglioti |
| galena | 400 | 62.59 | 62.59 | 138.1 | 0.2154 | 0.8235 | 80 | 0.9738 | 1.518 | False | truth |
| galena | 331 | 68.94 | 68.95 | 117.3 | 0.2969 | 1 | 50 | 0.9667 | 1.692 | False | Caglioti |
| galena | 420 | 71 | 71 | 223 | 0.2971 | 1 | 50 | 1.343 | 1.732 | False | Caglioti |
| galena | 422 | 78.99 | 78.99 | 133.8 | 0.374 | 1 | 50 | 0.7796 | 1.689 | False | Caglioti |
| galena | 511 | 84.84 | 84.83 | 79.98 | 0.3018 | 0.7597 | 50 | 0.8919 | 1.711 | False | Caglioti |
| zincite | 100 | 31.76 | 31.76 | 4234 | 0.07807 | 0.7855 | 50 | 1.777 | 1.753 | True | Caglioti |
| zincite | 002 | 34.42 | 34.43 | 1477 | 0.08555 | 0.7426 | 50 | 1.353 | 1.713 | False | Caglioti |
| zincite | 101 | 36.24 | 36.24 | 3243 | 0.08829 | 1 | 50 | 1.393 | 1.721 | False | Caglioti |
| zincite | 102 | 47.51 | 47.52 | 366.8 | 0.1421 | 0.7784 | 50 | 0.5783 | 1.724 | False | Caglioti |
| zincite | 110 | 56.54 | 56.54 | 2858 | 0.1026 | 0.8099 | 50 | 1.797 | 1.709 | True | Caglioti |
| zincite | 103 | 62.81 | 62.81 | 629.5 | 0.1476 | 1 | 80 | 1.31 | 1.512 | False | truth |
| zincite | 200 | 66.3 | 66.3 | 190.3 | 0.1445 | 0.9505 | 50 | 0.6832 | 1.721 | False | Caglioti |
| zincite | 112 | 67.88 | 67.88 | 832.4 | 0.1246 | 1 | 50 | 1.354 | 1.748 | False | Caglioti |
| zincite | 201 | 69 | 69.01 | 369.6 | 0.1675 | 0.6263 | 50 | 1.088 | 1.726 | False | Caglioti |
| zincite | 202 | 76.87 | 76.86 | 53.51 | 0.2491 | 1 | 50 | 0.9991 | 1.695 | False | Caglioti |

### Caglioti width functions per phase (from the other reflections) and their prediction at the target
| phase | U | V | W | n_reflections | target | fwhm_reference | fwhm_caglioti | caglioti_error_pct |
|---|---|---|---|---|---|---|---|---|
| galena | -0.1671 | 0.3341 | -0.05596 | 9 | 400 | 0.2154 | 0.2922 | 35.65 |
| zincite | 0.339 | -0.2819 | 0.06368 | 9 | 103 | 0.1476 | 0.1341 | -9.172 |

### Misfit thresholds for the pair fits
| sep_factor | model | n_points | dim | threshold |
|---|---|---|---|---|
| 0.5 | free pair | 200 | 11 | 1.33 |
| 0.5 | Caglioti-constrained pair | 200 | 9 | 1.31 |
| 1 | free pair | 200 | 11 | 1.32 |
| 1 | Caglioti-constrained pair | 200 | 9 | 1.31 |
| 2 | free pair | 200 | 11 | 1.32 |
| 2 | Caglioti-constrained pair | 200 | 9 | 1.31 |

### Results, better of the two optimizers per replicate (median [IQR])
| sep_factor | model | n | PbS(400) FWHM err % | ZnO(103) FWHM err % | PbS pos err (deg) | ZnO pos err (deg) | deviance/dof | recovered | flagged | threshold |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | free pair | 30 | +16.2 [+11.8, +18.8] | +4.5 [+3.3, +6.0] | 0.029 [0.022, 0.034] | 0.002 [0.001, 0.003] | 1.036 [1.005, 1.063] | 0/30 | 0/30 | 1.325 |
| 0.5 | Caglioti-constrained pair | 30 | +35.8 [+35.8, +35.8] | -9.2 [-9.2, -9.2] | 0.025 [0.022, 0.030] | 0.002 [0.001, 0.002] | 1.039 [1.001, 1.067] | 0/30 | 0/30 | 1.311 |
| 1 | free pair | 30 | -15.6 [-18.5, -13.8] | +5.8 [+4.5, +8.2] | 0.009 [0.007, 0.011] | 0.002 [0.001, 0.003] | 1.052 [0.985, 1.113] | 3/30 | 0/30 | 1.321 |
| 1 | Caglioti-constrained pair | 30 | +35.7 [+35.7, +35.7] | -9.1 [-9.1, -9.1] | 0.030 [0.027, 0.032] | 0.007 [0.006, 0.008] | 1.105 [1.053, 1.169] | 0/30 | 0/30 | 1.307 |
| 2 | free pair | 30 | +2.7 [+1.1, +4.5] | +1.2 [+0.1, +2.5] | 0.002 [0.001, 0.003] | 0.001 [0.001, 0.001] | 1.060 [1.029, 1.091] | 23/30 | 0/30 | 1.322 |
| 2 | Caglioti-constrained pair | 30 | +35.5 [+35.5, +35.5] | -9.2 [-9.2, -9.2] | 0.013 [0.011, 0.015] | 0.002 [0.002, 0.003] | 1.109 [1.087, 1.145] | 0/30 | 0/30 | 1.308 |

### Per optimizer
| sep_factor | model | method | reached_min | recovered | flagged | labels_swapped |
|---|---|---|---|---|---|---|
| 0.5 | free pair | CMA-ES+TRF | 18/30 | 0/30 | 1/30 | 21/30 |
| 0.5 | free pair | MS-TRF | 30/30 | 0/30 | 0/30 | 14/30 |
| 0.5 | Caglioti-constrained pair | CMA-ES+TRF | 30/30 | 0/30 | 0/30 | 0/30 |
| 0.5 | Caglioti-constrained pair | MS-TRF | 30/30 | 0/30 | 0/30 | 0/30 |
| 1 | free pair | CMA-ES+TRF | 15/30 | 3/30 | 3/30 | 12/30 |
| 1 | free pair | MS-TRF | 30/30 | 3/30 | 0/30 | 17/30 |
| 1 | Caglioti-constrained pair | CMA-ES+TRF | 26/30 | 0/30 | 4/30 | 4/30 |
| 1 | Caglioti-constrained pair | MS-TRF | 30/30 | 0/30 | 0/30 | 0/30 |
| 2 | free pair | CMA-ES+TRF | 21/30 | 17/30 | 9/30 | 3/30 |
| 2 | free pair | MS-TRF | 30/30 | 23/30 | 0/30 | 0/30 |
| 2 | Caglioti-constrained pair | CMA-ES+TRF | 30/30 | 0/30 | 0/30 | 0/30 |
| 2 | Caglioti-constrained pair | MS-TRF | 30/30 | 0/30 | 0/30 | 0/30 |

### Free vs Caglioti-constrained pair, absolute width errors (Wilcoxon paired by replicate, Holm)
| sep_factor | metric | n | median_free | median_constrained | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|
| 0.5 | abs PbS(400) FWHM error (%) | 30 | 16.5 | 35.8 | -19.3 | <1e-4 | <1e-4 |
| 0.5 | abs ZnO(103) FWHM error (%) | 30 | 4.54 | 9.18 | -4.63 | <1e-4 | <1e-4 |
| 1 | abs PbS(400) FWHM error (%) | 30 | 15.6 | 35.7 | -20.1 | <1e-4 | <1e-4 |
| 1 | abs ZnO(103) FWHM error (%) | 30 | 5.82 | 9.14 | -3.33 | <1e-4 | <1e-4 |
| 2 | abs PbS(400) FWHM error (%) | 30 | 2.81 | 35.5 | -32.7 | <1e-4 | <1e-4 |
| 2 | abs ZnO(103) FWHM error (%) | 30 | 1.64 | 9.16 | -7.53 | <1e-4 | <1e-4 |
