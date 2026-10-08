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
