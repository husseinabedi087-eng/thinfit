# Full study: statistics

Wilcoxon signed-rank tests are two-sided and paired by seed; Friedman tests compare all methods with seeds as blocks. p_holm: Holm-corrected within each table (per condition for pairwise method comparisons). median_diff (effect size): median of the paired differences a - b. delta_chi2: objective minus the lowest value any method reached on that dataset; reached_min: delta_chi2 <= 1. Paired differences in chi2 or delta_chi2 smaller than 0.001 (optimizer round-off between fits that reached the same minimum) count as ties: the Wilcoxon test drops them and the Friedman test ranks them as ties.

Misfit thresholds (Monte Carlo, 2000 clean patterns, seeds 100000-101999, objective/dof at the TRUE parameters, 99th percentile): study 4 (deviance) 1.0858 (mean 1.0176, sd 0.0289); study 5 (Gaussian chi2) 1.2606 for 4 parameters, 1.2670 for 5 parameters, 1.2801 for 7 parameters.

## Study 4: XRD misspecification (better of CMA-ES+TRF and MS-TRF per dataset)
False-alarm rate of the threshold 1.0858 on the clean S0 fits: 0/30.

### CMA-ES+TRF failures (delta_chi2 > 1 against the better of the two)
| scenario | fit_type | n | failures | median_delta_chi2 | max_delta_chi2 | failure_rate | ms_trf_failures |
|---|---|---|---|---|---|---|---|
| S0 clean | naive | 30 | 0 | 5.46e-12 | 1.23e-11 | 0 | 0 |
| S1 hump | naive | 30 | 0 | 1.82e-11 | 3.15e-10 | 0 | 0 |
| S1 hump | remedy | 30 | 1 | 7.05e-12 | 784 | 0.0333 | 0 |
| S2 instrument | naive | 30 | 0 | 4.77e-12 | 1.5e-11 | 0 | 0 |
| S2 instrument | remedy | 30 | 0 | 4.32e-12 | 1.82e-11 | 0 | 0 |
| S3 anisotropy | naive | 30 | 2 | 7.73e-11 | 745 | 0.0667 | 0 |
| S3 anisotropy | remedy | 30 | 1 | 9.32e-12 | 469 | 0.0333 | 0 |
| S4 asymmetry | naive | 30 | 1 | 1.41e-11 | 589 | 0.0333 | 0 |
| S5 combined | naive | 30 | 4 | 2.01e-10 | 856 | 0.133 | 0 |
| S5 combined | remedy | 30 | 0 | 5.09e-11 | 1.64e-10 | 0 | 0 |

### Misfit flags and parameters at a bound
| scenario | fit_type | n | flagged | at_bound | median_dev_per_dof |
|---|---|---|---|---|---|
| S0 clean | naive | 30 | 0/30 | 0/30 | 1.01 |
| S1 hump | naive | 30 | 30/30 | 0/30 | 2.24 |
| S1 hump | remedy | 30 | 0/30 | 0/30 | 1.03 |
| S2 instrument | naive | 30 | 0/30 | 0/30 | 1.01 |
| S2 instrument | remedy | 30 | 0/30 | 0/30 | 1.01 |
| S3 anisotropy | naive | 30 | 30/30 | 24/30 | 1.52 |
| S3 anisotropy | remedy | 30 | 0/30 | 0/30 | 1.01 |
| S4 asymmetry | naive | 30 | 30/30 | 0/30 | 2.1 |
| S5 combined | naive | 30 | 30/30 | 7/30 | 3.79 |
| S5 combined | remedy | 30 | 30/30 | 0/30 | 1.91 |

### Naive vs remedied fit, absolute errors (Wilcoxon, Holm across all rows)
| scenario | metric | n | median_naive | median_remedy | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|
| S1 hump | abs ZnO D error (%) | 30 | 4.84 | 4.07 | 2.58 | 0.0327 | 0.196 |
| S1 hump | abs PbS D error (%) | 30 | 8.38 | 1.96 | 6.52 | <1e-4 | <1e-4 |
| S1 hump | abs ZnO eps error (%) | 30 | 19.7 | 7.06 | 16.9 | <1e-4 | 0.000208 |
| S1 hump | abs PbS eps error (%) | 30 | 21 | 2.64 | 17 | <1e-4 | <1e-4 |
| S1 hump | abs ZnO(103) FWHM error (%) | 30 | 7 | 1.55 | 6.15 | <1e-4 | <1e-4 |
| S1 hump | abs PbS(400) FWHM error (%) | 30 | 5.07 | 0.561 | 4.25 | <1e-4 | <1e-4 |
| S2 instrument | abs ZnO D error (%) | 30 | 12.2 | 3.17 | 10.7 | <1e-4 | <1e-4 |
| S2 instrument | abs PbS D error (%) | 30 | 3.29 | 1.4 | 2.94 | 0.000189 | 0.00151 |
| S2 instrument | abs ZnO eps error (%) | 30 | 7.39 | 5.25 | 6.56 | 0.0732 | 0.366 |
| S2 instrument | abs PbS eps error (%) | 30 | 2.9 | 2.68 | 0.165 | 0.349 | 1 |
| S2 instrument | abs ZnO(103) FWHM error (%) | 30 | 3.72 | 1.02 | 3.43 | 0.000153 | 0.00138 |
| S2 instrument | abs PbS(400) FWHM error (%) | 30 | 1.19 | 0.678 | 0.836 | 0.00761 | 0.0533 |
| S3 anisotropy | abs ZnO D error (%) | 30 | 733 | 6.47 | 727 | <1e-4 | <1e-4 |
| S3 anisotropy | abs PbS D error (%) | 30 | 1.37 | 1.21 | 0.345 | 0.49 | 1 |
| S3 anisotropy | abs ZnO eps error (%) | 30 | 90.8 | 9.35 | 81.8 | <1e-4 | <1e-4 |
| S3 anisotropy | abs PbS eps error (%) | 30 | 2.48 | 2.56 | 0.613 | 0.158 | 0.632 |
| S3 anisotropy | abs ZnO(103) FWHM error (%) | 30 | 3.12 | 1.21 | 2.01 | <1e-4 | <1e-4 |
| S3 anisotropy | abs PbS(400) FWHM error (%) | 30 | 0.688 | 0.735 | -0.0423 | 0.529 | 1 |
| S5 combined | abs ZnO D error (%) | 30 | 539 | 5.58 | 529 | <1e-4 | <1e-4 |
| S5 combined | abs PbS D error (%) | 30 | 13.8 | 1.44 | 12.5 | <1e-4 | <1e-4 |
| S5 combined | abs ZnO eps error (%) | 30 | 125 | 11.6 | 110 | <1e-4 | <1e-4 |
| S5 combined | abs PbS eps error (%) | 30 | 25.8 | 3.6 | 23.8 | <1e-4 | <1e-4 |
| S5 combined | abs ZnO(103) FWHM error (%) | 30 | 14.5 | 4.57 | 9.65 | <1e-4 | <1e-4 |
| S5 combined | abs PbS(400) FWHM error (%) | 30 | 3.67 | 1.29 | 2.41 | <1e-4 | <1e-4 |

### CMA-ES+TRF vs MS-TRF, objective on the same datasets
| scenario | fit_type | n | median_chi2_diff_cma_minus_ms | p | p_holm |
|---|---|---|---|---|---|
| S0 clean | naive | 30 | 0 | 1 | 1 |
| S1 hump | naive | 30 | 0 | 1 | 1 |
| S1 hump | remedy | 30 | 0 | 0.317 | 1 |
| S2 instrument | naive | 30 | 0 | 1 | 1 |
| S2 instrument | remedy | 30 | 0 | 1 | 1 |
| S3 anisotropy | naive | 30 | 0 | 0.18 | 1 |
| S3 anisotropy | remedy | 30 | 0 | 0.317 | 1 |
| S4 asymmetry | naive | 30 | 0 | 0.317 | 1 |
| S5 combined | naive | 30 | 0 | 0.0679 | 0.679 |
| S5 combined | remedy | 30 | 0 | 1 | 1 |

## Study 5: edge misspecification
E4: BIC picks m = 2 in 30/30 seeds

### Pairwise comparisons of absolute errors (Wilcoxon, Holm across all rows)
| scenario | metric | a | b | n | median_a | median_b | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|---|---|
| E0 clean | abs Eg error (meV) | tangent | joint_base | 30 | 12.6 | 0.857 | 12 | <1e-4 | <1e-4 |
| E0 clean | abs Eu error (%) | tangent | joint_base | 30 | 93.1 | 2.05 | 90.5 | <1e-4 | <1e-4 |
| E1 exciton | abs Eg error (meV) | tangent | joint_base | 30 | 12.6 | 48 | -33.5 | <1e-4 | 0.000264 |
| E1 exciton | abs Eg error (meV) | joint_base | joint_extended | 30 | 48 | 1.08 | 45.8 | <1e-4 | <1e-4 |
| E1 exciton | abs Eg error (meV) | tangent | joint_extended | 30 | 12.6 | 1.08 | 11.4 | <1e-4 | <1e-4 |
| E1 exciton | abs Eu error (%) | tangent | joint_base | 30 | 14.1 | 59.7 | -43.2 | 0.000137 | 0.00055 |
| E1 exciton | abs Eu error (%) | joint_base | joint_extended | 30 | 59.7 | 4.2 | 55.3 | <1e-4 | <1e-4 |
| E1 exciton | abs Eu error (%) | tangent | joint_extended | 30 | 14.1 | 4.2 | 8.44 | <1e-4 | 0.000495 |
| E2 fringes | abs Eg error (meV) | tangent | joint_base | 30 | 68.7 | 13.5 | 54.4 | <1e-4 | <1e-4 |
| E2 fringes | abs Eu error (%) | tangent | joint_base | 30 | 157 | 72.1 | 87.5 | <1e-4 | <1e-4 |
| E3 scatter | abs Eg error (meV) | tangent | joint_base | 30 | 87.7 | 8.35 | 79.6 | <1e-4 | <1e-4 |
| E3 scatter | abs Eg error (meV) | joint_base | joint_extended | 30 | 8.35 | 0.878 | 7.68 | <1e-4 | <1e-4 |
| E3 scatter | abs Eg error (meV) | tangent | joint_extended | 30 | 87.7 | 0.878 | 87.2 | <1e-4 | <1e-4 |
| E3 scatter | abs Eu error (%) | tangent | joint_base | 30 | 83.2 | 63.8 | 21.8 | <1e-4 | <1e-4 |
| E3 scatter | abs Eu error (%) | joint_base | joint_extended | 30 | 63.8 | 3.13 | 61 | <1e-4 | <1e-4 |
| E3 scatter | abs Eu error (%) | tangent | joint_extended | 30 | 83.2 | 3.13 | 79.2 | <1e-4 | <1e-4 |
| E4 indirect | abs Eg error (meV) | tangent | tangent_m2 | 30 | 557 | 73.9 | 484 | 0.00202 | 0.00202 |
| E4 indirect | abs Eg error (meV) | joint_m0.5 | joint_m2 | 30 | 498 | 1.43 | 496 | <1e-4 | <1e-4 |
| E4 indirect | abs Eg error (meV) | tangent_m2 | joint_m2 | 30 | 73.9 | 1.43 | 72.1 | <1e-4 | <1e-4 |
| E4 indirect | abs Eu error (%) | tangent | tangent_m2 | 12 | 192 | 982 | -779 | 0.000488 | 0.00146 |
| E4 indirect | abs Eu error (%) | joint_m0.5 | joint_m2 | 30 | 187 | 11.1 | 177 | <1e-4 | <1e-4 |
| E4 indirect | abs Eu error (%) | tangent_m2 | joint_m2 | 12 | 982 | 11.1 | 964 | 0.000488 | 0.00146 |

## Study 1: overlapping pair
| separation_fwhm | method | n | reached_min | recovered | median_max_fwhm_err | median_seconds |
|---|---|---|---|---|---|---|
| 0.5 | MS-TRF | 30 | 29/30 | 1/30 | 0.303 | 4.15 |
| 0.5 | CMA-ES | 30 | 16/30 | 0/30 | 0.343 | 5.61 |
| 0.5 | CMA-ES+TRF | 30 | 28/30 | 2/30 | 0.239 | 5.36 |
| 0.5 | DE | 30 | 2/30 | 0/30 | 0.604 | 4.88 |
| 0.5 | PSO | 30 | 1/30 | 0/30 | 1.34 | 3.16 |
| 0.5 | GWO | 30 | 0/30 | 0/30 | 0.9 | 4.04 |
| 1 | MS-TRF | 30 | 30/30 | 15/30 | 0.0491 | 4.09 |
| 1 | CMA-ES | 30 | 20/30 | 12/30 | 0.0761 | 5.72 |
| 1 | CMA-ES+TRF | 30 | 29/30 | 15/30 | 0.0491 | 5.42 |
| 1 | DE | 30 | 0/30 | 2/30 | 0.181 | 4.7 |
| 1 | PSO | 30 | 4/30 | 5/30 | 0.9 | 3.08 |
| 1 | GWO | 30 | 0/30 | 0/30 | 0.9 | 4.02 |
| 2 | MS-TRF | 30 | 30/30 | 26/30 | 0.0349 | 4.02 |
| 2 | CMA-ES | 30 | 25/30 | 23/30 | 0.0368 | 5.48 |
| 2 | CMA-ES+TRF | 30 | 30/30 | 26/30 | 0.0349 | 5.21 |
| 2 | DE | 30 | 1/30 | 8/30 | 0.071 | 4.76 |
| 2 | PSO | 30 | 8/30 | 6/30 | 0.559 | 3.17 |
| 2 | GWO | 30 | 0/30 | 0/30 | 0.9 | 4.13 |

### Friedman across methods
| separation_fwhm | metric | n_seeds | chi2_F | p | p_holm |
|---|---|---|---|---|---|
| 0.5 | delta_chi2 | 30 | 132 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | 30 | 130 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | 30 | 126 | <1e-4 | <1e-4 |
| 0.5 | max_fwhm_rel_err | 30 | 47.7 | <1e-4 | <1e-4 |
| 1 | max_fwhm_rel_err | 30 | 60.2 | <1e-4 | <1e-4 |
| 2 | max_fwhm_rel_err | 30 | 75.4 | <1e-4 | <1e-4 |

### Pairwise Wilcoxon (Holm within separation and metric)
| separation_fwhm | metric | a | b | n | median_a | median_b | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|---|---|
| 0.5 | delta_chi2 | MS-TRF | CMA-ES | 30 | 0 | 0.655 | -0.409 | 0.000455 | 0.00182 |
| 0.5 | delta_chi2 | MS-TRF | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.0593 | 0.119 |
| 0.5 | delta_chi2 | MS-TRF | DE | 30 | 0 | 10 | -10 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | MS-TRF | PSO | 30 | 0 | 9.86 | -9.86 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | MS-TRF | GWO | 30 | 0 | 4.91e+04 | -4.91e+04 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | CMA-ES | CMA-ES+TRF | 30 | 0.655 | 0 | 0 | 0.000982 | 0.00294 |
| 0.5 | delta_chi2 | CMA-ES | DE | 30 | 0.655 | 10 | -3.98 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | CMA-ES | PSO | 30 | 0.655 | 9.86 | -5.02 | <1e-4 | 0.000408 |
| 0.5 | delta_chi2 | CMA-ES | GWO | 30 | 0.655 | 4.91e+04 | -4.91e+04 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | CMA-ES+TRF | DE | 30 | 0 | 10 | -9.76 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | CMA-ES+TRF | PSO | 30 | 0 | 9.86 | -9.5 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | CMA-ES+TRF | GWO | 30 | 0 | 4.91e+04 | -4.91e+04 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | DE | PSO | 30 | 10 | 9.86 | -1.24 | 0.1 | 0.119 |
| 0.5 | delta_chi2 | DE | GWO | 30 | 10 | 4.91e+04 | -4.91e+04 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | PSO | GWO | 30 | 9.86 | 4.91e+04 | -4.9e+04 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | MS-TRF | CMA-ES | 30 | 0 | 0 | 0 | 0.00335 | 0.0167 |
| 1 | delta_chi2 | MS-TRF | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.317 | 0.317 |
| 1 | delta_chi2 | MS-TRF | DE | 30 | 0 | 13 | -13 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | MS-TRF | PSO | 30 | 0 | 28.2 | -28.2 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | MS-TRF | GWO | 30 | 0 | 4.29e+04 | -4.29e+04 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | CMA-ES | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.00335 | 0.0167 |
| 1 | delta_chi2 | CMA-ES | DE | 30 | 0 | 13 | -8.79 | 0.0128 | 0.0257 |
| 1 | delta_chi2 | CMA-ES | PSO | 30 | 0 | 28.2 | -24.7 | <1e-4 | 0.000249 |
| 1 | delta_chi2 | CMA-ES | GWO | 30 | 0 | 4.29e+04 | -4.29e+04 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | CMA-ES+TRF | DE | 30 | 0 | 13 | -13 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | CMA-ES+TRF | PSO | 30 | 0 | 28.2 | -28.2 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | CMA-ES+TRF | GWO | 30 | 0 | 4.29e+04 | -4.29e+04 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | DE | PSO | 30 | 13 | 28.2 | -9.43 | 0.00761 | 0.0228 |
| 1 | delta_chi2 | DE | GWO | 30 | 13 | 4.29e+04 | -4.29e+04 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | PSO | GWO | 30 | 28.2 | 4.29e+04 | -4.28e+04 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | MS-TRF | CMA-ES | 30 | 0 | 0 | 0 | 0.0431 | 0.129 |
| 2 | delta_chi2 | MS-TRF | CMA-ES+TRF | 30 | 0 | 0 | 0 | 1 | 1 |
| 2 | delta_chi2 | MS-TRF | DE | 30 | 0 | 7.12 | -7.12 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | MS-TRF | PSO | 30 | 0 | 312 | -312 | <1e-4 | 0.000321 |
| 2 | delta_chi2 | MS-TRF | GWO | 30 | 0 | 3.7e+04 | -3.7e+04 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | CMA-ES | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.0431 | 0.129 |
| 2 | delta_chi2 | CMA-ES | DE | 30 | 0 | 7.12 | -6.69 | <1e-4 | 0.000594 |
| 2 | delta_chi2 | CMA-ES | PSO | 30 | 0 | 312 | -300 | 0.000355 | 0.00178 |
| 2 | delta_chi2 | CMA-ES | GWO | 30 | 0 | 3.7e+04 | -3.69e+04 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | CMA-ES+TRF | DE | 30 | 0 | 7.12 | -7.12 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | CMA-ES+TRF | PSO | 30 | 0 | 312 | -312 | <1e-4 | 0.000321 |
| 2 | delta_chi2 | CMA-ES+TRF | GWO | 30 | 0 | 3.7e+04 | -3.7e+04 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | DE | PSO | 30 | 7.12 | 312 | -217 | 0.00277 | 0.0111 |
| 2 | delta_chi2 | DE | GWO | 30 | 7.12 | 3.7e+04 | -3.67e+04 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | PSO | GWO | 30 | 312 | 3.7e+04 | -3.45e+04 | <1e-4 | <1e-4 |
| 0.5 | max_fwhm_rel_err | MS-TRF | CMA-ES | 30 | 0.303 | 0.343 | -2.55e-08 | 0.626 | 1 |
| 0.5 | max_fwhm_rel_err | MS-TRF | CMA-ES+TRF | 30 | 0.303 | 0.239 | -3.15e-08 | 0.761 | 1 |
| 0.5 | max_fwhm_rel_err | MS-TRF | DE | 30 | 0.303 | 0.604 | -0.176 | 0.0208 | 0.125 |
| 0.5 | max_fwhm_rel_err | MS-TRF | PSO | 30 | 0.303 | 1.34 | -1.03 | <1e-4 | <1e-4 |
| 0.5 | max_fwhm_rel_err | MS-TRF | GWO | 30 | 0.303 | 0.9 | -0.775 | <1e-4 | 0.000196 |
| 0.5 | max_fwhm_rel_err | CMA-ES | CMA-ES+TRF | 30 | 0.343 | 0.239 | 0 | 0.808 | 1 |
| 0.5 | max_fwhm_rel_err | CMA-ES | DE | 30 | 0.343 | 0.604 | -0.279 | 0.1 | 0.502 |
| 0.5 | max_fwhm_rel_err | CMA-ES | PSO | 30 | 0.343 | 1.34 | -0.787 | 0.00192 | 0.0192 |
| 0.5 | max_fwhm_rel_err | CMA-ES | GWO | 30 | 0.343 | 0.9 | -0.791 | 0.00219 | 0.0197 |
| 0.5 | max_fwhm_rel_err | CMA-ES+TRF | DE | 30 | 0.239 | 0.604 | -0.212 | 0.00538 | 0.0377 |
| 0.5 | max_fwhm_rel_err | CMA-ES+TRF | PSO | 30 | 0.239 | 1.34 | -0.871 | <1e-4 | 0.00035 |
| 0.5 | max_fwhm_rel_err | CMA-ES+TRF | GWO | 30 | 0.239 | 0.9 | -0.791 | 0.000189 | 0.00226 |
| 0.5 | max_fwhm_rel_err | DE | PSO | 30 | 0.604 | 1.34 | -0.833 | 0.00277 | 0.0221 |
| 0.5 | max_fwhm_rel_err | DE | GWO | 30 | 0.604 | 0.9 | -0.636 | 0.00134 | 0.0147 |
| 0.5 | max_fwhm_rel_err | PSO | GWO | 30 | 1.34 | 0.9 | 0.251 | 0.328 | 1 |
| 1 | max_fwhm_rel_err | MS-TRF | CMA-ES | 30 | 0.0491 | 0.0761 | -2.52e-08 | 0.00993 | 0.0497 |
| 1 | max_fwhm_rel_err | MS-TRF | CMA-ES+TRF | 30 | 0.0491 | 0.0491 | -9.08e-10 | 0.584 | 1 |
| 1 | max_fwhm_rel_err | MS-TRF | DE | 30 | 0.0491 | 0.181 | -0.112 | <1e-4 | 0.000559 |
| 1 | max_fwhm_rel_err | MS-TRF | PSO | 30 | 0.0491 | 0.9 | -0.855 | <1e-4 | <1e-4 |
| 1 | max_fwhm_rel_err | MS-TRF | GWO | 30 | 0.0491 | 0.9 | -0.86 | <1e-4 | <1e-4 |
| 1 | max_fwhm_rel_err | CMA-ES | CMA-ES+TRF | 30 | 0.0761 | 0.0491 | 0 | 0.00649 | 0.0454 |
| 1 | max_fwhm_rel_err | CMA-ES | DE | 30 | 0.0761 | 0.181 | -0.0382 | 0.808 | 1 |
| 1 | max_fwhm_rel_err | CMA-ES | PSO | 30 | 0.0761 | 0.9 | -0.258 | 0.012 | 0.0497 |
| 1 | max_fwhm_rel_err | CMA-ES | GWO | 30 | 0.0761 | 0.9 | -0.81 | 0.00664 | 0.0454 |
| 1 | max_fwhm_rel_err | CMA-ES+TRF | DE | 30 | 0.0491 | 0.181 | -0.0991 | 0.00046 | 0.00368 |
| 1 | max_fwhm_rel_err | CMA-ES+TRF | PSO | 30 | 0.0491 | 0.9 | -0.855 | <1e-4 | <1e-4 |
| 1 | max_fwhm_rel_err | CMA-ES+TRF | GWO | 30 | 0.0491 | 0.9 | -0.86 | <1e-4 | <1e-4 |
| 1 | max_fwhm_rel_err | DE | PSO | 30 | 0.181 | 0.9 | -0.738 | 0.000111 | 0.000995 |
| 1 | max_fwhm_rel_err | DE | GWO | 30 | 0.181 | 0.9 | -0.779 | <1e-4 | <1e-4 |
| 1 | max_fwhm_rel_err | PSO | GWO | 30 | 0.9 | 0.9 | 0.0385 | 0.382 | 1 |
| 2 | max_fwhm_rel_err | MS-TRF | CMA-ES | 30 | 0.0349 | 0.0368 | 9.86e-09 | 0.245 | 0.641 |
| 2 | max_fwhm_rel_err | MS-TRF | CMA-ES+TRF | 30 | 0.0349 | 0.0349 | 4.95e-09 | 0.0636 | 0.254 |
| 2 | max_fwhm_rel_err | MS-TRF | DE | 30 | 0.0349 | 0.071 | -0.0402 | <1e-4 | 0.000635 |
| 2 | max_fwhm_rel_err | MS-TRF | PSO | 30 | 0.0349 | 0.559 | -0.513 | <1e-4 | <1e-4 |
| 2 | max_fwhm_rel_err | MS-TRF | GWO | 30 | 0.0349 | 0.9 | -0.882 | <1e-4 | <1e-4 |
| 2 | max_fwhm_rel_err | CMA-ES | CMA-ES+TRF | 30 | 0.0368 | 0.0349 | 0 | 0.214 | 0.641 |
| 2 | max_fwhm_rel_err | CMA-ES | DE | 30 | 0.0368 | 0.071 | -0.0331 | 0.00146 | 0.00874 |
| 2 | max_fwhm_rel_err | CMA-ES | PSO | 30 | 0.0368 | 0.559 | -0.513 | 0.000209 | 0.00146 |
| 2 | max_fwhm_rel_err | CMA-ES | GWO | 30 | 0.0368 | 0.9 | -0.882 | <1e-4 | <1e-4 |
| 2 | max_fwhm_rel_err | CMA-ES+TRF | DE | 30 | 0.0349 | 0.071 | -0.0402 | <1e-4 | 0.000635 |
| 2 | max_fwhm_rel_err | CMA-ES+TRF | PSO | 30 | 0.0349 | 0.559 | -0.513 | <1e-4 | <1e-4 |
| 2 | max_fwhm_rel_err | CMA-ES+TRF | GWO | 30 | 0.0349 | 0.9 | -0.882 | <1e-4 | <1e-4 |
| 2 | max_fwhm_rel_err | DE | PSO | 30 | 0.071 | 0.559 | -0.122 | 0.00664 | 0.0332 |
| 2 | max_fwhm_rel_err | DE | GWO | 30 | 0.071 | 0.9 | -0.85 | <1e-4 | 0.000208 |
| 2 | max_fwhm_rel_err | PSO | GWO | 30 | 0.559 | 0.9 | -0.77 | 0.256 | 0.641 |

## Study 3: absorption edge
### Error distributions, median [IQR]
| eu_true | method | n | Eg err (meV) | |Eg err| (meV) | Eu err (%) | Eu defined |
|---|---|---|---|---|---|---|
| 0.03 | Tangent (conventional) | 30 | -5.7 [-10.7, +12.9] | 12.6 [6.2, 23.7] | +1990.6 [+810.6, +3932.1] | 28/30 |
| 0.03 | MS-TRF | 30 | -0.1 [-0.7, +0.6] | 0.7 [0.4, 0.9] | -0.4 [-4.7, +3.3] | 30/30 |
| 0.03 | DE | 30 | -0.1 [-0.7, +0.6] | 0.7 [0.4, 0.9] | -0.4 [-4.7, +3.3] | 30/30 |
| 0.03 | CMA-ES | 30 | -0.1 [-0.7, +0.6] | 0.7 [0.4, 0.9] | -1.2 [-4.7, +3.3] | 30/30 |
| 0.08 | Tangent (conventional) | 30 | -5.7 [-10.7, +12.9] | 12.6 [6.2, 23.7] | +93.1 [+66.0, +126.6] | 30/30 |
| 0.08 | MS-TRF | 30 | +0.0 [-0.7, +0.9] | 0.9 [0.5, 1.3] | -0.1 [-1.8, +2.6] | 30/30 |
| 0.08 | DE | 30 | +0.0 [-0.7, +0.9] | 0.9 [0.5, 1.3] | -0.1 [-1.8, +2.6] | 30/30 |
| 0.08 | CMA-ES | 30 | +0.0 [-0.7, +0.9] | 0.9 [0.5, 1.3] | -0.4 [-2.1, +2.6] | 30/30 |
| 0.15 | Tangent (conventional) | 30 | -5.7 [-10.7, +12.9] | 12.6 [6.2, 23.7] | +26.5 [+15.8, +33.7] | 30/30 |
| 0.15 | MS-TRF | 30 | +0.3 [-0.8, +1.2] | 1.2 [0.5, 1.6] | +0.4 [-1.2, +1.9] | 30/30 |
| 0.15 | DE | 30 | +0.3 [-0.8, +1.2] | 1.2 [0.5, 1.6] | +0.4 [-1.2, +1.9] | 30/30 |
| 0.15 | CMA-ES | 30 | +0.3 [-0.8, +1.2] | 1.2 [0.5, 1.6] | +0.4 [-1.2, +1.9] | 30/30 |

### Pairwise Wilcoxon on absolute errors
| eu_true | metric | a | b | n | median_a | median_b | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|---|---|
| 0.03 | abs_eg_meV | CMA-ES | DE | 30 | 0.653 | 0.653 | -4.83e-08 | 0.761 | 1 |
| 0.03 | abs_eg_meV | CMA-ES | MS-TRF | 30 | 0.653 | 0.653 | 1.83e-09 | 0.612 | 1 |
| 0.03 | abs_eg_meV | CMA-ES | Tangent (conventional) | 30 | 0.653 | 12.6 | -12.4 | <1e-4 | <1e-4 |
| 0.03 | abs_eg_meV | DE | MS-TRF | 30 | 0.653 | 0.653 | -8.86e-08 | 0.792 | 1 |
| 0.03 | abs_eg_meV | DE | Tangent (conventional) | 30 | 0.653 | 12.6 | -12.4 | <1e-4 | <1e-4 |
| 0.03 | abs_eg_meV | MS-TRF | Tangent (conventional) | 30 | 0.653 | 12.6 | -12.4 | <1e-4 | <1e-4 |
| 0.03 | abs_eu_pct | CMA-ES | DE | 30 | 4.51 | 4.51 | -3.72e-06 | 0.262 | 1 |
| 0.03 | abs_eu_pct | CMA-ES | MS-TRF | 30 | 4.51 | 4.51 | -1.29e-07 | 0.641 | 1 |
| 0.03 | abs_eu_pct | CMA-ES | Tangent (conventional) | 28 | 4.51 | 1.99e+03 | -1.99e+03 | <1e-4 | <1e-4 |
| 0.03 | abs_eu_pct | DE | MS-TRF | 30 | 4.51 | 4.51 | 3.41e-06 | 0.164 | 1 |
| 0.03 | abs_eu_pct | DE | Tangent (conventional) | 28 | 4.51 | 1.99e+03 | -1.99e+03 | <1e-4 | <1e-4 |
| 0.03 | abs_eu_pct | MS-TRF | Tangent (conventional) | 28 | 4.51 | 1.99e+03 | -1.99e+03 | <1e-4 | <1e-4 |
| 0.08 | abs_eg_meV | CMA-ES | DE | 30 | 0.857 | 0.857 | -5.19e-07 | 0.205 | 1 |
| 0.08 | abs_eg_meV | CMA-ES | MS-TRF | 30 | 0.857 | 0.857 | -8.92e-08 | 0.28 | 1 |
| 0.08 | abs_eg_meV | CMA-ES | Tangent (conventional) | 30 | 0.857 | 12.6 | -12 | <1e-4 | <1e-4 |
| 0.08 | abs_eg_meV | DE | MS-TRF | 30 | 0.857 | 0.857 | 7.34e-07 | 0.129 | 1 |
| 0.08 | abs_eg_meV | DE | Tangent (conventional) | 30 | 0.857 | 12.6 | -12 | <1e-4 | <1e-4 |
| 0.08 | abs_eg_meV | MS-TRF | Tangent (conventional) | 30 | 0.857 | 12.6 | -12 | <1e-4 | <1e-4 |
| 0.08 | abs_eu_pct | CMA-ES | DE | 30 | 2.32 | 2.05 | -1.03e-06 | 0.655 | 1 |
| 0.08 | abs_eu_pct | CMA-ES | MS-TRF | 30 | 2.32 | 2.05 | 1.06e-07 | 0.245 | 1 |
| 0.08 | abs_eu_pct | CMA-ES | Tangent (conventional) | 30 | 2.32 | 93.1 | -83.3 | <1e-4 | <1e-4 |
| 0.08 | abs_eu_pct | DE | MS-TRF | 30 | 2.05 | 2.05 | 1.13e-06 | 0.339 | 1 |
| 0.08 | abs_eu_pct | DE | Tangent (conventional) | 30 | 2.05 | 93.1 | -90.5 | <1e-4 | <1e-4 |
| 0.08 | abs_eu_pct | MS-TRF | Tangent (conventional) | 30 | 2.05 | 93.1 | -90.5 | <1e-4 | <1e-4 |
| 0.15 | abs_eg_meV | CMA-ES | DE | 30 | 1.15 | 1.15 | 9.28e-07 | 0.289 | 1 |
| 0.15 | abs_eg_meV | CMA-ES | MS-TRF | 30 | 1.15 | 1.15 | -8.64e-09 | 0.626 | 1 |
| 0.15 | abs_eg_meV | CMA-ES | Tangent (conventional) | 30 | 1.15 | 12.6 | -12.1 | <1e-4 | <1e-4 |
| 0.15 | abs_eg_meV | DE | MS-TRF | 30 | 1.15 | 1.15 | -9.8e-07 | 0.229 | 1 |
| 0.15 | abs_eg_meV | DE | Tangent (conventional) | 30 | 1.15 | 12.6 | -12.1 | <1e-4 | <1e-4 |
| 0.15 | abs_eg_meV | MS-TRF | Tangent (conventional) | 30 | 1.15 | 12.6 | -12.1 | <1e-4 | <1e-4 |
| 0.15 | abs_eu_pct | CMA-ES | DE | 30 | 1.72 | 1.72 | 5.43e-07 | 0.919 | 1 |
| 0.15 | abs_eu_pct | CMA-ES | MS-TRF | 30 | 1.72 | 1.72 | -5.79e-08 | 0.57 | 1 |
| 0.15 | abs_eu_pct | CMA-ES | Tangent (conventional) | 30 | 1.72 | 26.5 | -23.8 | <1e-4 | <1e-4 |
| 0.15 | abs_eu_pct | DE | MS-TRF | 30 | 1.72 | 1.72 | 3.15e-07 | 0.598 | 1 |
| 0.15 | abs_eu_pct | DE | Tangent (conventional) | 30 | 1.72 | 26.5 | -23.8 | <1e-4 | <1e-4 |
| 0.15 | abs_eu_pct | MS-TRF | Tangent (conventional) | 30 | 1.72 | 26.5 | -23.8 | <1e-4 | <1e-4 |

## Study 2: whole pattern
### Success at the main budget (30k)
| width_model | method | n | reached_min | recovered | median_max_fwhm_err | median_seconds |
|---|---|---|---|---|---|---|
| free | MS-TRF | 30 | 30/30 | 1/30 | 0.145 | 91.6 |
| free | CMA-ES | 30 | 0/30 | 0/30 | 0.369 | 93.5 |
| free | CMA-ES+TRF | 30 | 28/30 | 1/30 | 0.145 | 94 |
| free | DE | 30 | 0/30 | 0/30 | 0.997 | 93.7 |
| free | PSO | 30 | 0/30 | 0/30 | 5.11 | 89.6 |
| free | GWO | 30 | 0/30 | 0/30 | 0.966 | 99.3 |
| shared_eta | MS-TRF | 30 | 30/30 | 5/30 | 0.0763 | 92.6 |
| shared_eta | CMA-ES | 30 | 12/30 | 4/30 | 0.156 | 94 |
| shared_eta | CMA-ES+TRF | 30 | 29/30 | 5/30 | 0.0763 | 93.8 |
| shared_eta | DE | 30 | 0/30 | 0/30 | 0.935 | 93.3 |
| shared_eta | PSO | 30 | 0/30 | 0/30 | 5.09 | 90.5 |
| shared_eta | GWO | 30 | 0/30 | 0/30 | 0.966 | 99.1 |
| wh | MS-TRF | 30 | 30/30 | 25/30 | 0.0188 | 93.2 |
| wh | CMA-ES | 30 | 11/30 | 13/30 | 0.0358 | 96.3 |
| wh | CMA-ES+TRF | 30 | 30/30 | 25/30 | 0.0188 | 93.9 |
| wh | DE | 30 | 0/30 | 0/30 | 0.28 | 96.5 |
| wh | PSO | 30 | 0/30 | 0/30 | 0.722 | 94 |
| wh | GWO | 30 | 0/30 | 0/30 | 7.24 | 68.4 |

### Budget sweep: change from 10k to 30k to 60k
| width_model | method | reached_min 10k (%) | reached_min 30k (%) | reached_min 60k (%) | recovered 10k (%) | recovered 30k (%) | recovered 60k (%) |
|---|---|---|---|---|---|---|---|
| free | CMA-ES | 0 | 0 | 7 | 0 | 0 | 3 |
| free | CMA-ES+TRF | 83 | 93 | 97 | 3 | 3 | 3 |
| free | DE | 0 | 0 | 0 | 0 | 0 | 0 |
| free | GWO | 0 | 0 | 0 | 0 | 0 | 0 |
| free | MS-TRF | 97 | 100 | 100 | 3 | 3 | 3 |
| free | PSO | 0 | 0 | 0 | 0 | 0 | 0 |
| shared_eta | CMA-ES | 0 | 40 | 60 | 0 | 13 | 13 |
| shared_eta | CMA-ES+TRF | 80 | 97 | 100 | 13 | 17 | 17 |
| shared_eta | DE | 0 | 0 | 0 | 0 | 0 | 0 |
| shared_eta | GWO | 0 | 0 | 0 | 0 | 0 | 0 |
| shared_eta | MS-TRF | 100 | 100 | 100 | 17 | 17 | 17 |
| shared_eta | PSO | 0 | 0 | 0 | 0 | 0 | 0 |
| wh | CMA-ES | 0 | 37 | 73 | 0 | 43 | 57 |
| wh | CMA-ES+TRF | 100 | 100 | 100 | 83 | 83 | 83 |
| wh | DE | 0 | 0 | 0 | 0 | 0 | 3 |
| wh | GWO | 0 | 0 | 0 | 0 | 0 | 0 |
| wh | MS-TRF | 100 | 100 | 100 | 83 | 83 | 83 |
| wh | PSO | 0 | 0 | 0 | 0 | 0 | 0 |

### Budget sweep, full table
| width_model | method | budget | n | reached_min | recovered | median_delta_chi2 | median_seconds |
|---|---|---|---|---|---|---|---|
| free | CMA-ES | 10000 | 30 | 0 | 0 | 1.45e+04 | 22.6 |
| free | CMA-ES | 30000 | 30 | 0 | 0 | 231 | 93.5 |
| free | CMA-ES | 60000 | 30 | 0.0667 | 0.0333 | 3.63 | 138 |
| free | CMA-ES+TRF | 10000 | 30 | 0.833 | 0.0333 | 5.3e-10 | 22.8 |
| free | CMA-ES+TRF | 30000 | 30 | 0.933 | 0.0333 | 1.88e-10 | 94 |
| free | CMA-ES+TRF | 60000 | 30 | 0.967 | 0.0333 | 9.62e-11 | 138 |
| free | DE | 10000 | 30 | 0 | 0 | 1.46e+05 | 21.9 |
| free | DE | 30000 | 30 | 0 | 0 | 1.04e+04 | 93.7 |
| free | DE | 60000 | 30 | 0 | 0 | 597 | 135 |
| free | GWO | 10000 | 30 | 0 | 0 | 5.72e+05 | 22.9 |
| free | GWO | 30000 | 30 | 0 | 0 | 5.73e+05 | 99.3 |
| free | GWO | 60000 | 30 | 0 | 0 | 5.73e+05 | 139 |
| free | MS-TRF | 10000 | 30 | 0.967 | 0.0333 | 1.81e-10 | 22.3 |
| free | MS-TRF | 30000 | 30 | 1 | 0.0333 | 2.25e-11 | 91.6 |
| free | MS-TRF | 60000 | 30 | 1 | 0.0333 | 0 | 134 |
| free | PSO | 10000 | 30 | 0 | 0 | 2.01e+05 | 21.2 |
| free | PSO | 30000 | 30 | 0 | 0 | 1.99e+05 | 89.6 |
| free | PSO | 60000 | 30 | 0 | 0 | 1.99e+05 | 127 |
| shared_eta | CMA-ES | 10000 | 30 | 0 | 0 | 5.45e+03 | 22.9 |
| shared_eta | CMA-ES | 30000 | 30 | 0.4 | 0.133 | 6.44 | 94 |
| shared_eta | CMA-ES | 60000 | 30 | 0.6 | 0.133 | 0 | 138 |
| shared_eta | CMA-ES+TRF | 10000 | 30 | 0.8 | 0.133 | 3.82e-11 | 22.7 |
| shared_eta | CMA-ES+TRF | 30000 | 30 | 0.967 | 0.167 | 2.07e-11 | 93.8 |
| shared_eta | CMA-ES+TRF | 60000 | 30 | 1 | 0.167 | 2.27e-12 | 137 |
| shared_eta | DE | 10000 | 30 | 0 | 0 | 1.5e+05 | 21.8 |
| shared_eta | DE | 30000 | 30 | 0 | 0 | 9.96e+03 | 93.3 |
| shared_eta | DE | 60000 | 30 | 0 | 0 | 318 | 135 |
| shared_eta | GWO | 10000 | 30 | 0 | 0 | 5.72e+05 | 23.1 |
| shared_eta | GWO | 30000 | 30 | 0 | 0 | 5.73e+05 | 99.1 |
| shared_eta | GWO | 60000 | 30 | 0 | 0 | 5.71e+05 | 139 |
| shared_eta | MS-TRF | 10000 | 30 | 1 | 0.167 | 1.43e-11 | 22.1 |
| shared_eta | MS-TRF | 30000 | 30 | 1 | 0.167 | 1.02e-11 | 92.6 |
| shared_eta | MS-TRF | 60000 | 30 | 1 | 0.167 | 5.91e-12 | 132 |
| shared_eta | PSO | 10000 | 30 | 0 | 0 | 1.94e+05 | 21 |
| shared_eta | PSO | 30000 | 30 | 0 | 0 | 1.93e+05 | 90.5 |
| shared_eta | PSO | 60000 | 30 | 0 | 0 | 1.93e+05 | 128 |
| wh | CMA-ES | 10000 | 30 | 0 | 0 | 2.64e+03 | 23.6 |
| wh | CMA-ES | 30000 | 30 | 0.367 | 0.433 | 24.2 | 96.3 |
| wh | CMA-ES | 60000 | 30 | 0.733 | 0.567 | 1.36e-12 | 140 |
| wh | CMA-ES+TRF | 10000 | 30 | 1 | 0.833 | 2.02e-11 | 23.4 |
| wh | CMA-ES+TRF | 30000 | 30 | 1 | 0.833 | 1.41e-11 | 93.9 |
| wh | CMA-ES+TRF | 60000 | 30 | 1 | 0.833 | 3.41e-12 | 138 |
| wh | DE | 10000 | 30 | 0 | 0 | 7.71e+04 | 23.2 |
| wh | DE | 30000 | 30 | 0 | 0 | 3.66e+03 | 96.5 |
| wh | DE | 60000 | 30 | 0 | 0.0333 | 158 | 137 |
| wh | GWO | 10000 | 30 | 0 | 0 | 5.54e+05 | 19.8 |
| wh | GWO | 30000 | 30 | 0 | 0 | 5.7e+05 | 68.4 |
| wh | GWO | 60000 | 30 | 0 | 0 | 5.64e+05 | 95 |
| wh | MS-TRF | 10000 | 30 | 1 | 0.833 | 1.14e-11 | 22.2 |
| wh | MS-TRF | 30000 | 30 | 1 | 0.833 | 8.87e-12 | 93.2 |
| wh | MS-TRF | 60000 | 30 | 1 | 0.833 | 7.28e-12 | 133 |
| wh | PSO | 10000 | 30 | 0 | 0 | 7.93e+04 | 22.2 |
| wh | PSO | 30000 | 30 | 0 | 0 | 7.91e+04 | 94 |
| wh | PSO | 60000 | 30 | 0 | 0 | 7.91e+04 | 133 |

### Friedman across methods (main budget)
| width_model | metric | n_seeds | chi2_F | p | p_holm |
|---|---|---|---|---|---|
| free | delta_chi2 | 30 | 150 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | 30 | 149 | <1e-4 | <1e-4 |
| wh | delta_chi2 | 30 | 148 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | 30 | 128 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | 30 | 119 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | 30 | 119 | <1e-4 | <1e-4 |

### Pairwise Wilcoxon (Holm within width model and metric)
| width_model | metric | a | b | n | median_a | median_b | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|---|---|
| free | delta_chi2 | MS-TRF | CMA-ES | 30 | 0 | 231 | -231 | <1e-4 | <1e-4 |
| free | delta_chi2 | MS-TRF | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.18 | 0.18 |
| free | delta_chi2 | MS-TRF | DE | 30 | 0 | 1.04e+04 | -1.04e+04 | <1e-4 | <1e-4 |
| free | delta_chi2 | MS-TRF | PSO | 30 | 0 | 1.99e+05 | -1.99e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | MS-TRF | GWO | 30 | 0 | 5.73e+05 | -5.73e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES | CMA-ES+TRF | 30 | 231 | 0 | 231 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES | DE | 30 | 231 | 1.04e+04 | -1.01e+04 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES | PSO | 30 | 231 | 1.99e+05 | -1.99e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES | GWO | 30 | 231 | 5.73e+05 | -5.73e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES+TRF | DE | 30 | 0 | 1.04e+04 | -1.04e+04 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES+TRF | PSO | 30 | 0 | 1.99e+05 | -1.99e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES+TRF | GWO | 30 | 0 | 5.73e+05 | -5.73e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | DE | PSO | 30 | 1.04e+04 | 1.99e+05 | -1.87e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | DE | GWO | 30 | 1.04e+04 | 5.73e+05 | -5.63e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | PSO | GWO | 30 | 1.99e+05 | 5.73e+05 | -3.64e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | MS-TRF | CMA-ES | 30 | 0 | 6.44 | -6.44 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | MS-TRF | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.317 | 0.317 |
| shared_eta | delta_chi2 | MS-TRF | DE | 30 | 0 | 9.96e+03 | -9.96e+03 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | MS-TRF | PSO | 30 | 0 | 1.93e+05 | -1.93e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | MS-TRF | GWO | 30 | 0 | 5.73e+05 | -5.73e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES | CMA-ES+TRF | 30 | 6.44 | 0 | 5.85 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES | DE | 30 | 6.44 | 9.96e+03 | -9.91e+03 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES | PSO | 30 | 6.44 | 1.93e+05 | -1.93e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES | GWO | 30 | 6.44 | 5.73e+05 | -5.73e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES+TRF | DE | 30 | 0 | 9.96e+03 | -9.95e+03 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES+TRF | PSO | 30 | 0 | 1.93e+05 | -1.93e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES+TRF | GWO | 30 | 0 | 5.73e+05 | -5.73e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | DE | PSO | 30 | 9.96e+03 | 1.93e+05 | -1.87e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | DE | GWO | 30 | 9.96e+03 | 5.73e+05 | -5.63e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | PSO | GWO | 30 | 1.93e+05 | 5.73e+05 | -3.85e+05 | <1e-4 | <1e-4 |
| wh | delta_chi2 | MS-TRF | CMA-ES | 30 | 0 | 24.2 | -24.2 | <1e-4 | <1e-4 |
| wh | delta_chi2 | MS-TRF | CMA-ES+TRF | 30 | 0 | 0 | 0 | 1 | 1 |
| wh | delta_chi2 | MS-TRF | DE | 30 | 0 | 3.66e+03 | -3.66e+03 | <1e-4 | <1e-4 |
| wh | delta_chi2 | MS-TRF | PSO | 30 | 0 | 7.91e+04 | -7.91e+04 | <1e-4 | <1e-4 |
| wh | delta_chi2 | MS-TRF | GWO | 30 | 0 | 5.7e+05 | -5.7e+05 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES | CMA-ES+TRF | 30 | 24.2 | 0 | 24.2 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES | DE | 30 | 24.2 | 3.66e+03 | -3.51e+03 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES | PSO | 30 | 24.2 | 7.91e+04 | -7.89e+04 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES | GWO | 30 | 24.2 | 5.7e+05 | -5.7e+05 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES+TRF | DE | 30 | 0 | 3.66e+03 | -3.66e+03 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES+TRF | PSO | 30 | 0 | 7.91e+04 | -7.91e+04 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES+TRF | GWO | 30 | 0 | 5.7e+05 | -5.7e+05 | <1e-4 | <1e-4 |
| wh | delta_chi2 | DE | PSO | 30 | 3.66e+03 | 7.91e+04 | -7.48e+04 | <1e-4 | <1e-4 |
| wh | delta_chi2 | DE | GWO | 30 | 3.66e+03 | 5.7e+05 | -5.66e+05 | <1e-4 | <1e-4 |
| wh | delta_chi2 | PSO | GWO | 30 | 7.91e+04 | 5.7e+05 | -4.88e+05 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | MS-TRF | CMA-ES | 30 | 0.145 | 0.369 | -0.259 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | MS-TRF | CMA-ES+TRF | 30 | 0.145 | 0.145 | -1.01e-07 | 0.556 | 1 |
| free | max_fwhm_rel_err | MS-TRF | DE | 30 | 0.145 | 0.997 | -0.839 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | MS-TRF | PSO | 30 | 0.145 | 5.11 | -5.01 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | MS-TRF | GWO | 30 | 0.145 | 0.966 | -0.853 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | CMA-ES | CMA-ES+TRF | 30 | 0.369 | 0.145 | 0.259 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | CMA-ES | DE | 30 | 0.369 | 0.997 | -0.57 | 0.0221 | 0.0663 |
| free | max_fwhm_rel_err | CMA-ES | PSO | 30 | 0.369 | 5.11 | -4.37 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | CMA-ES | GWO | 30 | 0.369 | 0.966 | -0.695 | 0.00219 | 0.00875 |
| free | max_fwhm_rel_err | CMA-ES+TRF | DE | 30 | 0.145 | 0.997 | -0.838 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | CMA-ES+TRF | PSO | 30 | 0.145 | 5.11 | -5.01 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | CMA-ES+TRF | GWO | 30 | 0.145 | 0.966 | -0.853 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | DE | PSO | 30 | 0.997 | 5.11 | -3.81 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | DE | GWO | 30 | 0.997 | 0.966 | -0.0655 | 0.626 | 1 |
| free | max_fwhm_rel_err | PSO | GWO | 30 | 5.11 | 0.966 | 3.61 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | MS-TRF | CMA-ES | 30 | 0.0763 | 0.156 | -0.0677 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | MS-TRF | CMA-ES+TRF | 30 | 0.0763 | 0.0763 | 6.64e-09 | 0.318 | 0.318 |
| shared_eta | max_fwhm_rel_err | MS-TRF | DE | 30 | 0.0763 | 0.935 | -0.87 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | MS-TRF | PSO | 30 | 0.0763 | 5.09 | -5.03 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | MS-TRF | GWO | 30 | 0.0763 | 0.966 | -0.925 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | CMA-ES | CMA-ES+TRF | 30 | 0.156 | 0.0763 | 0.0677 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | CMA-ES | DE | 30 | 0.156 | 0.935 | -0.668 | 0.0197 | 0.059 |
| shared_eta | max_fwhm_rel_err | CMA-ES | PSO | 30 | 0.156 | 5.09 | -4.42 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | CMA-ES | GWO | 30 | 0.156 | 0.966 | -0.912 | 0.00017 | 0.00068 |
| shared_eta | max_fwhm_rel_err | CMA-ES+TRF | DE | 30 | 0.0763 | 0.935 | -0.87 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | CMA-ES+TRF | PSO | 30 | 0.0763 | 5.09 | -5.03 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | CMA-ES+TRF | GWO | 30 | 0.0763 | 0.966 | -0.925 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | DE | PSO | 30 | 0.935 | 5.09 | -3.62 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | DE | GWO | 30 | 0.935 | 0.966 | -0.28 | 0.0293 | 0.059 |
| shared_eta | max_fwhm_rel_err | PSO | GWO | 30 | 5.09 | 0.966 | 3.32 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | MS-TRF | CMA-ES | 30 | 0.0188 | 0.0358 | -0.0114 | 0.00104 | 0.00415 |
| wh | max_fwhm_rel_err | MS-TRF | CMA-ES+TRF | 30 | 0.0188 | 0.0188 | -6.87e-09 | 0.919 | 0.919 |
| wh | max_fwhm_rel_err | MS-TRF | DE | 30 | 0.0188 | 0.28 | -0.264 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | MS-TRF | PSO | 30 | 0.0188 | 0.722 | -0.698 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | MS-TRF | GWO | 30 | 0.0188 | 7.24 | -7.22 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | CMA-ES | CMA-ES+TRF | 30 | 0.0358 | 0.0188 | 0.0114 | 0.00104 | 0.00415 |
| wh | max_fwhm_rel_err | CMA-ES | DE | 30 | 0.0358 | 0.28 | -0.211 | 0.0699 | 0.14 |
| wh | max_fwhm_rel_err | CMA-ES | PSO | 30 | 0.0358 | 0.722 | -0.645 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | CMA-ES | GWO | 30 | 0.0358 | 7.24 | -7.22 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | CMA-ES+TRF | DE | 30 | 0.0188 | 0.28 | -0.264 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | CMA-ES+TRF | PSO | 30 | 0.0188 | 0.722 | -0.698 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | CMA-ES+TRF | GWO | 30 | 0.0188 | 7.24 | -7.22 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | DE | PSO | 30 | 0.28 | 0.722 | -0.435 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | DE | GWO | 30 | 0.28 | 7.24 | -6.96 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | PSO | GWO | 30 | 0.722 | 7.24 | -6.33 | <1e-4 | <1e-4 |

## Summary tables (median [IQR])
```

STUDY 4  XRD misspecification  (better of CMA-ES+TRF and MS-TRF per dataset, 30k evals; signed relative errors in %)
     scenario fit_type  n                   ZnO D                PbS D                 ZnO eps              PbS eps
     S0 clean    naive 30       -1.7 [-3.7, +2.8]    +0.4 [-0.6, +1.5]       -2.7 [-8.1, +5.2]    +1.2 [-0.9, +3.0]
      S1 hump    naive 30       +4.3 [+1.7, +8.1]   -8.4 [-10.0, -7.3]    +19.7 [+15.2, +26.7] -21.0 [-24.0, -17.8]
      S1 hump   remedy 30       -1.8 [-4.7, +3.5]    -1.8 [-3.7, -0.3]       -0.6 [-6.2, +8.0]    -2.2 [-6.4, -0.3]
S2 instrument    naive 30     -12.2 [-14.4, -9.8]    -3.3 [-4.2, -2.1]      -7.0 [-12.3, -3.0]    -1.2 [-4.0, +1.3]
S2 instrument   remedy 30       -0.5 [-3.5, +2.8]    +0.2 [-0.7, +1.5]       +0.4 [-5.1, +4.6]    +1.1 [-1.7, +3.6]
S3 anisotropy    naive 30 +733.3 [+733.3, +733.3]    -0.6 [-1.8, +0.7]    +90.8 [+88.1, +91.7]    -1.1 [-3.0, +2.0]
S3 anisotropy   remedy 30       -2.2 [-6.5, +5.3]    -0.0 [-1.2, +1.1]       -2.8 [-9.7, +6.5]    -0.0 [-2.1, +2.8]
 S4 asymmetry    naive 30       -1.4 [-3.6, +1.7]    +0.1 [-1.6, +1.6]       +1.6 [-0.7, +8.8]    +4.3 [+1.2, +7.5]
  S5 combined    naive 30 +538.8 [+389.7, +713.2] -13.8 [-15.2, -13.1] +124.6 [+115.5, +128.6] -25.8 [-28.0, -24.0]
  S5 combined   remedy 30       +2.8 [-3.8, +8.3]    -1.0 [-2.9, +0.4]     +10.3 [+2.9, +19.4]    +1.8 [-1.9, +4.2]
     scenario fit_type  n        ZnO(103) FWHM     PbS(400) FWHM         deviance/dof      seconds flagged (> 1.0858) D/eps at bound D at 500 nm
     S0 clean    naive 30    -0.2 [-1.9, +1.1] +0.1 [-0.3, +0.8] 1.010 [0.998, 1.023]  93 [69, 95]               0/30           0/30        0/30
      S1 hump    naive 30    +7.0 [+6.1, +8.8] -5.1 [-5.6, -4.1] 2.244 [2.202, 2.290]  93 [68, 94]              30/30           0/30        0/30
      S1 hump   remedy 30    +0.6 [-0.8, +1.9] -0.5 [-1.1, +0.3] 1.031 [1.017, 1.046]  94 [68, 96]               0/30           0/30        0/30
S2 instrument    naive 30    +3.7 [+2.5, +4.4] +1.1 [+0.5, +1.8] 1.010 [0.993, 1.019]  93 [68, 95]               0/30           0/30        0/30
S2 instrument   remedy 30    +0.2 [-1.1, +1.0] +0.2 [-0.3, +1.0] 1.010 [0.993, 1.019] 99 [72, 100]               0/30           0/30        0/30
S3 anisotropy    naive 30    -3.1 [-4.0, -2.8] -0.0 [-0.6, +0.7] 1.520 [1.499, 1.573]  92 [69, 95]              30/30          24/30       24/30
S3 anisotropy   remedy 30    +0.5 [-1.0, +1.2] +0.1 [-0.5, +0.8] 1.009 [0.996, 1.022]  93 [68, 95]               0/30           0/30        0/30
 S4 asymmetry    naive 30    +2.1 [+1.1, +2.6] +1.8 [+1.2, +2.4] 2.103 [2.059, 2.123]  91 [70, 94]              30/30           0/30        0/30
  S5 combined    naive 30 +14.5 [+12.7, +15.0] -3.7 [-4.4, -3.2] 3.792 [3.719, 3.852]  92 [67, 94]              30/30           7/30        7/30
  S5 combined   remedy 30    +4.6 [+2.7, +5.2] +1.3 [+0.7, +1.8] 1.906 [1.892, 1.930] 98 [73, 101]              30/30           0/30        0/30

STUDY 5  Absorption-edge misspecification  (MS-TRF, 8k evals; tangents have no chi2)
   scenario       fit_type  n            Eg err (meV)       |Eg err| (meV)               Eu err (%)            red. chi2 Eu defined flagged (> MC 99 %)
   E0 clean        tangent 30     -5.7 [-10.7, +12.9]     12.6 [6.2, 23.7]    +93.1 [+66.0, +126.6]                    -      30/30                   -
   E0 clean     joint_base 30       +0.0 [-0.7, +0.9]       0.9 [0.5, 1.3]        -0.1 [-1.8, +2.6]    0.98 [0.92, 1.01]      30/30                0/30
 E1 exciton        tangent 30     -6.3 [-13.9, +10.0]     12.6 [6.5, 28.2]       +4.5 [-3.4, +24.3]                    -      30/30                   -
 E1 exciton     joint_base 30    -48.0 [-51.7, -43.0]    48.0 [43.0, 51.7]     +59.7 [+48.8, +66.2] 12.31 [12.08, 12.50]      30/30               30/30
 E1 exciton joint_extended 30       +0.3 [-0.9, +1.5]       1.1 [0.6, 2.2]        -1.6 [-4.1, +4.0]    0.98 [0.93, 1.02]      30/30                0/30
 E2 fringes        tangent 30    +68.7 [+58.7, +73.4]    68.7 [58.7, 73.4]  +157.4 [+139.8, +176.5]                    -      30/30                   -
 E2 fringes     joint_base 30    +13.5 [+12.5, +14.2]    13.5 [12.5, 14.2]     +72.1 [+69.4, +74.7]    2.86 [2.74, 2.97]      30/30               30/30
 E3 scatter        tangent 30   +87.7 [+67.3, +106.7]   87.7 [67.3, 106.7]    +83.2 [+69.8, +106.8]                    -      30/30                   -
 E3 scatter     joint_base 30       +8.3 [+7.5, +9.0]       8.3 [7.5, 9.0]     +63.8 [+61.3, +66.2]    2.52 [2.43, 2.66]      30/30               30/30
 E3 scatter joint_extended 30       +0.0 [-0.9, +0.9]       0.9 [0.4, 1.4]        -1.1 [-2.9, +3.2]    0.98 [0.92, 1.01]      30/30                0/30
E4 indirect        tangent 30 +556.9 [+554.6, +560.1] 556.9 [554.6, 560.1]  +192.3 [+184.6, +200.2]                    -      30/30                   -
E4 indirect     tangent_m2 30   -73.9 [-113.3, -54.4]   73.9 [54.4, 113.3] +981.7 [+562.2, +2280.3]                    -      12/30                   -
E4 indirect     joint_m0.5 30 +498.3 [+496.0, +500.4] 498.3 [496.0, 500.4]  +187.5 [+185.5, +190.9]    4.29 [4.17, 4.42]      30/30               30/30
E4 indirect       joint_m2 30       +0.2 [-1.1, +2.1]       1.4 [0.6, 2.8]      +1.1 [-14.1, +10.5]    0.98 [0.92, 1.01]      30/30                0/30

E4: BIC selects m = 2 in 30/30 seeds
BIC(m=0.5) - BIC(m=2): median 660 min 527
```

Figures: figures\revision
