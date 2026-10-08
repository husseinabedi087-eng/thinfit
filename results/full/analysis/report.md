# Full study: statistics

Wilcoxon signed-rank tests are two-sided and paired by seed; Friedman tests compare all methods with seeds as blocks. p_holm: Holm-corrected within each table (per condition for pairwise method comparisons). median_diff (effect size): median of the paired differences a - b. delta_chi2: objective minus the lowest value any method reached on that dataset; reached_min: delta_chi2 <= 1. Paired differences in chi2 or delta_chi2 smaller than 0.001 (optimizer round-off between fits that reached the same minimum) count as ties: the Wilcoxon test drops them and the Friedman test ranks them as ties.

Misfit thresholds (Monte Carlo, 2000 clean patterns, seeds 100000-101999, objective/dof at the TRUE parameters, 99th percentile): study 4 (deviance) 1.0829 (mean 1.0162, sd 0.0279); study 5 (Gaussian chi2) 1.2819 for 4 parameters, 1.2885 for 5 parameters, 1.3018 for 7 parameters.

## Study 4: XRD misspecification (better of CMA-ES+TRF and MS-TRF per dataset)
False-alarm rate of the threshold 1.0829 on the clean S0 fits: 0/30.

### CMA-ES+TRF failures (delta_chi2 > 1 against the better of the two)
| scenario | fit_type | n | failures | median_delta_chi2 | max_delta_chi2 | failure_rate | ms_trf_failures |
|---|---|---|---|---|---|---|---|
| S0 clean | naive | 30 | 1 | 1.59e-11 | 337 | 0.0333 | 0 |
| S1 hump | naive | 30 | 3 | 8.55e-11 | 891 | 0.1 | 0 |
| S1 hump | remedy | 30 | 1 | 1.32e-11 | 217 | 0.0333 | 0 |
| S2 instrument | naive | 30 | 3 | 1.18e-11 | 405 | 0.1 | 0 |
| S2 instrument | remedy | 30 | 2 | 1.18e-11 | 249 | 0.0667 | 0 |
| S3 anisotropy | naive | 30 | 1 | 2.61e-10 | 355 | 0.0333 | 0 |
| S3 anisotropy | remedy | 30 | 0 | 4.46e-11 | 2.85e-10 | 0 | 0 |
| S4 asymmetry | naive | 30 | 0 | 7.46e-11 | 3.14e-10 | 0 | 0 |
| S5 combined | naive | 30 | 1 | 4.12e-10 | 170 | 0.0333 | 0 |
| S5 combined | remedy | 30 | 0 | 5.64e-11 | 1.45e-09 | 0 | 0 |

### Misfit flags and parameters at a bound
| scenario | fit_type | n | flagged | at_bound | median_dev_per_dof |
|---|---|---|---|---|---|
| S0 clean | naive | 30 | 0/30 | 0/30 | 1 |
| S1 hump | naive | 30 | 30/30 | 0/30 | 2.25 |
| S1 hump | remedy | 30 | 2/30 | 0/30 | 1.03 |
| S2 instrument | naive | 30 | 0/30 | 0/30 | 1 |
| S2 instrument | remedy | 30 | 0/30 | 0/30 | 1 |
| S3 anisotropy | naive | 30 | 30/30 | 22/30 | 1.52 |
| S3 anisotropy | remedy | 30 | 0/30 | 0/30 | 1 |
| S4 asymmetry | naive | 30 | 30/30 | 0/30 | 2.11 |
| S5 combined | naive | 30 | 30/30 | 8/30 | 3.81 |
| S5 combined | remedy | 30 | 30/30 | 0/30 | 1.91 |

### Naive vs remedied fit, absolute errors (Wilcoxon, Holm across all rows)
| scenario | metric | n | median_naive | median_remedy | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|
| S1 hump | abs ZnO D error (%) | 30 | 4.86 | 3.39 | 2.99 | 0.00578 | 0.0462 |
| S1 hump | abs PbS D error (%) | 30 | 8.94 | 1.89 | 6.22 | <1e-4 | <1e-4 |
| S1 hump | abs ZnO eps error (%) | 30 | 19.1 | 6.89 | 15 | <1e-4 | <1e-4 |
| S1 hump | abs PbS eps error (%) | 30 | 21.5 | 3.51 | 17.1 | <1e-4 | <1e-4 |
| S1 hump | abs ZnO(103) FWHM error (%) | 30 | 6.54 | 1.56 | 5.43 | <1e-4 | <1e-4 |
| S1 hump | abs PbS(400) FWHM error (%) | 30 | 4.97 | 0.792 | 4.27 | <1e-4 | <1e-4 |
| S2 instrument | abs ZnO D error (%) | 30 | 11.4 | 3.32 | 10.2 | <1e-4 | <1e-4 |
| S2 instrument | abs PbS D error (%) | 30 | 3.04 | 1.84 | 2.53 | 0.0384 | 0.269 |
| S2 instrument | abs ZnO eps error (%) | 30 | 8.06 | 5.96 | 6.78 | 0.309 | 1 |
| S2 instrument | abs PbS eps error (%) | 30 | 3.37 | 4.21 | -0.195 | 0.152 | 0.911 |
| S2 instrument | abs ZnO(103) FWHM error (%) | 30 | 3.57 | 1.45 | 3.44 | <1e-4 | <1e-4 |
| S2 instrument | abs PbS(400) FWHM error (%) | 30 | 1.17 | 0.937 | 0.832 | 0.57 | 1 |
| S3 anisotropy | abs ZnO D error (%) | 30 | 733 | 4.46 | 728 | <1e-4 | <1e-4 |
| S3 anisotropy | abs PbS D error (%) | 30 | 1.41 | 1.78 | -0.0685 | 0.262 | 1 |
| S3 anisotropy | abs ZnO eps error (%) | 30 | 90 | 7.09 | 82.4 | <1e-4 | <1e-4 |
| S3 anisotropy | abs PbS eps error (%) | 30 | 3.95 | 3.72 | -0.0418 | 0.598 | 1 |
| S3 anisotropy | abs ZnO(103) FWHM error (%) | 30 | 3.54 | 1.67 | 1.97 | <1e-4 | 0.000797 |
| S3 anisotropy | abs PbS(400) FWHM error (%) | 30 | 0.829 | 0.858 | 0.0861 | 0.746 | 1 |
| S5 combined | abs ZnO D error (%) | 30 | 482 | 5.24 | 477 | <1e-4 | <1e-4 |
| S5 combined | abs PbS D error (%) | 30 | 14.6 | 1.89 | 12.2 | <1e-4 | <1e-4 |
| S5 combined | abs ZnO eps error (%) | 30 | 119 | 13.5 | 105 | <1e-4 | <1e-4 |
| S5 combined | abs PbS eps error (%) | 30 | 27.9 | 3.9 | 24.9 | <1e-4 | <1e-4 |
| S5 combined | abs ZnO(103) FWHM error (%) | 30 | 13.4 | 4.13 | 8.67 | <1e-4 | <1e-4 |
| S5 combined | abs PbS(400) FWHM error (%) | 30 | 4.1 | 1.18 | 3.06 | <1e-4 | <1e-4 |

### CMA-ES+TRF vs MS-TRF, objective on the same datasets
| scenario | fit_type | n | median_chi2_diff_cma_minus_ms | p | p_holm |
|---|---|---|---|---|---|
| S0 clean | naive | 30 | 0 | 0.317 | 1 |
| S1 hump | naive | 30 | 0 | 0.109 | 1 |
| S1 hump | remedy | 30 | 0 | 0.317 | 1 |
| S2 instrument | naive | 30 | 0 | 0.109 | 1 |
| S2 instrument | remedy | 30 | 0 | 0.18 | 1 |
| S3 anisotropy | naive | 30 | 0 | 0.317 | 1 |
| S3 anisotropy | remedy | 30 | 0 | 1 | 1 |
| S4 asymmetry | naive | 30 | 0 | 1 | 1 |
| S5 combined | naive | 30 | 0 | 0.317 | 1 |
| S5 combined | remedy | 30 | 0 | 1 | 1 |

## Study 5: edge misspecification
E4: BIC picks m = 2 in 30/30 seeds

### Pairwise comparisons of absolute errors (Wilcoxon, Holm across all rows)
| scenario | metric | a | b | n | median_a | median_b | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|---|---|
| E0 clean | abs Eg error (meV) | tangent | joint_base | 30 | 17.9 | 1.12 | 16.7 | <1e-4 | <1e-4 |
| E0 clean | abs Eu error (%) | tangent | joint_base | 30 | 85 | 1.24 | 84.3 | <1e-4 | <1e-4 |
| E1 exciton | abs Eg error (meV) | tangent | joint_base | 30 | 22.7 | 46.3 | -24.8 | 0.000232 | 0.00116 |
| E1 exciton | abs Eg error (meV) | joint_base | joint_extended | 30 | 46.3 | 1.03 | 45.9 | <1e-4 | <1e-4 |
| E1 exciton | abs Eg error (meV) | tangent | joint_extended | 30 | 22.7 | 1.03 | 21.2 | <1e-4 | <1e-4 |
| E1 exciton | abs Eu error (%) | tangent | joint_base | 30 | 17.7 | 58.4 | -34.3 | 0.00578 | 0.0116 |
| E1 exciton | abs Eu error (%) | joint_base | joint_extended | 30 | 58.4 | 4.02 | 55.8 | <1e-4 | <1e-4 |
| E1 exciton | abs Eu error (%) | tangent | joint_extended | 30 | 17.7 | 4.02 | 13.8 | <1e-4 | <1e-4 |
| E2 fringes | abs Eg error (meV) | tangent | joint_base | 30 | 53.6 | 13.4 | 41.2 | <1e-4 | <1e-4 |
| E2 fringes | abs Eu error (%) | tangent | joint_base | 30 | 200 | 71.7 | 125 | <1e-4 | <1e-4 |
| E3 scatter | abs Eg error (meV) | tangent | joint_base | 30 | 105 | 8.21 | 97.6 | <1e-4 | <1e-4 |
| E3 scatter | abs Eg error (meV) | joint_base | joint_extended | 30 | 8.21 | 0.903 | 7.75 | <1e-4 | <1e-4 |
| E3 scatter | abs Eg error (meV) | tangent | joint_extended | 30 | 105 | 0.903 | 104 | <1e-4 | <1e-4 |
| E3 scatter | abs Eu error (%) | tangent | joint_base | 30 | 78.2 | 63.5 | 15.1 | <1e-4 | <1e-4 |
| E3 scatter | abs Eu error (%) | joint_base | joint_extended | 30 | 63.5 | 2.1 | 61.9 | <1e-4 | <1e-4 |
| E3 scatter | abs Eu error (%) | tangent | joint_extended | 30 | 78.2 | 2.1 | 75.8 | <1e-4 | <1e-4 |
| E4 indirect | abs Eg error (meV) | tangent | tangent_m2 | 30 | 555 | 87.4 | 462 | 0.371 | 0.371 |
| E4 indirect | abs Eg error (meV) | joint_m0.5 | joint_m2 | 30 | 499 | 2.17 | 496 | <1e-4 | <1e-4 |
| E4 indirect | abs Eg error (meV) | tangent_m2 | joint_m2 | 30 | 87.4 | 2.17 | 86.1 | <1e-4 | <1e-4 |
| E4 indirect | abs Eu error (%) | tangent | tangent_m2 | 11 | 193 | 1.09e+03 | -895 | 0.000977 | 0.00391 |
| E4 indirect | abs Eu error (%) | joint_m0.5 | joint_m2 | 30 | 188 | 14.8 | 174 | <1e-4 | <1e-4 |
| E4 indirect | abs Eu error (%) | tangent_m2 | joint_m2 | 11 | 1.09e+03 | 14.8 | 1.09e+03 | 0.000977 | 0.00391 |

## Study 1: overlapping pair
| separation_fwhm | method | n | reached_min | recovered | median_max_fwhm_err | median_seconds |
|---|---|---|---|---|---|---|
| 0.5 | MS-TRF | 30 | 30/30 | 0/30 | 0.197 | 2.85 |
| 0.5 | CMA-ES | 30 | 17/30 | 0/30 | 0.265 | 3.92 |
| 0.5 | CMA-ES+TRF | 30 | 18/30 | 0/30 | 0.265 | 3.19 |
| 0.5 | DE | 30 | 1/30 | 0/30 | 0.523 | 3.44 |
| 0.5 | PSO | 30 | 4/30 | 0/30 | 1.56 | 2.08 |
| 0.5 | GWO | 30 | 0/30 | 0/30 | 0.9 | 2.73 |
| 1 | MS-TRF | 30 | 30/30 | 11/30 | 0.0573 | 2.85 |
| 1 | CMA-ES | 30 | 25/30 | 10/30 | 0.0648 | 3.94 |
| 1 | CMA-ES+TRF | 30 | 23/30 | 9/30 | 0.0776 | 3.2 |
| 1 | DE | 30 | 0/30 | 5/30 | 0.145 | 3.41 |
| 1 | PSO | 30 | 5/30 | 3/30 | 0.9 | 2.09 |
| 1 | GWO | 30 | 0/30 | 0/30 | 0.9 | 2.69 |
| 2 | MS-TRF | 30 | 30/30 | 22/30 | 0.032 | 2.85 |
| 2 | CMA-ES | 30 | 23/30 | 15/30 | 0.0507 | 3.9 |
| 2 | CMA-ES+TRF | 30 | 24/30 | 16/30 | 0.0464 | 3.21 |
| 2 | DE | 30 | 1/30 | 17/30 | 0.044 | 3.4 |
| 2 | PSO | 30 | 7/30 | 6/30 | 0.9 | 2.08 |
| 2 | GWO | 30 | 0/30 | 0/30 | 0.9 | 2.71 |

### Friedman across methods
| separation_fwhm | metric | n_seeds | chi2_F | p | p_holm |
|---|---|---|---|---|---|
| 0.5 | delta_chi2 | 30 | 127 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | 30 | 120 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | 30 | 112 | <1e-4 | <1e-4 |
| 0.5 | max_fwhm_rel_err | 30 | 30.3 | <1e-4 | <1e-4 |
| 1 | max_fwhm_rel_err | 30 | 68.2 | <1e-4 | <1e-4 |
| 2 | max_fwhm_rel_err | 30 | 58.3 | <1e-4 | <1e-4 |

### Pairwise Wilcoxon (Holm within separation and metric)
| separation_fwhm | metric | a | b | n | median_a | median_b | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|---|---|
| 0.5 | delta_chi2 | MS-TRF | CMA-ES | 30 | 0 | 0.603 | -0.603 | 0.000132 | 0.000527 |
| 0.5 | delta_chi2 | MS-TRF | CMA-ES+TRF | 30 | 0 | 0.138 | -0.138 | 0.000655 | 0.00196 |
| 0.5 | delta_chi2 | MS-TRF | DE | 30 | 0 | 9.85 | -9.85 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | MS-TRF | PSO | 30 | 0 | 9.37 | -9.37 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | MS-TRF | GWO | 30 | 0 | 4.88e+04 | -4.88e+04 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | CMA-ES | CMA-ES+TRF | 30 | 0.603 | 0.138 | 0 | 0.866 | 0.866 |
| 0.5 | delta_chi2 | CMA-ES | DE | 30 | 0.603 | 9.85 | -5.82 | <1e-4 | 0.000128 |
| 0.5 | delta_chi2 | CMA-ES | PSO | 30 | 0.603 | 9.37 | -7.52 | <1e-4 | 0.000109 |
| 0.5 | delta_chi2 | CMA-ES | GWO | 30 | 0.603 | 4.88e+04 | -4.88e+04 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | CMA-ES+TRF | DE | 30 | 0.138 | 9.85 | -4.11 | <1e-4 | 0.000161 |
| 0.5 | delta_chi2 | CMA-ES+TRF | PSO | 30 | 0.138 | 9.37 | -6.09 | <1e-4 | 0.000301 |
| 0.5 | delta_chi2 | CMA-ES+TRF | GWO | 30 | 0.138 | 4.88e+04 | -4.88e+04 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | DE | PSO | 30 | 9.85 | 9.37 | -2.3 | 0.0293 | 0.0587 |
| 0.5 | delta_chi2 | DE | GWO | 30 | 9.85 | 4.88e+04 | -4.88e+04 | <1e-4 | <1e-4 |
| 0.5 | delta_chi2 | PSO | GWO | 30 | 9.37 | 4.88e+04 | -4.88e+04 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | MS-TRF | CMA-ES | 30 | 0 | 0 | 0 | 0.00769 | 0.0231 |
| 1 | delta_chi2 | MS-TRF | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.0117 | 0.0234 |
| 1 | delta_chi2 | MS-TRF | DE | 30 | 0 | 18.2 | -18.2 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | MS-TRF | PSO | 30 | 0 | 128 | -128 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | MS-TRF | GWO | 30 | 0 | 4.39e+04 | -4.39e+04 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | CMA-ES | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.249 | 0.249 |
| 1 | delta_chi2 | CMA-ES | DE | 30 | 0 | 18.2 | -18.2 | 0.00038 | 0.00228 |
| 1 | delta_chi2 | CMA-ES | PSO | 30 | 0 | 128 | -128 | <1e-4 | 0.000328 |
| 1 | delta_chi2 | CMA-ES | GWO | 30 | 0 | 4.39e+04 | -4.39e+04 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | CMA-ES+TRF | DE | 30 | 0 | 18.2 | -14.2 | 0.00158 | 0.00633 |
| 1 | delta_chi2 | CMA-ES+TRF | PSO | 30 | 0 | 128 | -118 | 0.000435 | 0.00228 |
| 1 | delta_chi2 | CMA-ES+TRF | GWO | 30 | 0 | 4.39e+04 | -4.39e+04 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | DE | PSO | 30 | 18.2 | 128 | -91.3 | 0.000137 | 0.000962 |
| 1 | delta_chi2 | DE | GWO | 30 | 18.2 | 4.39e+04 | -4.39e+04 | <1e-4 | <1e-4 |
| 1 | delta_chi2 | PSO | GWO | 30 | 128 | 4.39e+04 | -4.34e+04 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | MS-TRF | CMA-ES | 30 | 0 | 0 | 0 | 0.018 | 0.0898 |
| 2 | delta_chi2 | MS-TRF | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.0277 | 0.111 |
| 2 | delta_chi2 | MS-TRF | DE | 30 | 0 | 4.88 | -4.88 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | MS-TRF | PSO | 30 | 0 | 1.09e+03 | -1.09e+03 | <1e-4 | 0.000216 |
| 2 | delta_chi2 | MS-TRF | GWO | 30 | 0 | 3.67e+04 | -3.67e+04 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | CMA-ES | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.317 | 0.635 |
| 2 | delta_chi2 | CMA-ES | DE | 30 | 0 | 4.88 | -2.78 | 0.349 | 0.635 |
| 2 | delta_chi2 | CMA-ES | PSO | 30 | 0 | 1.09e+03 | -473 | 0.00171 | 0.012 |
| 2 | delta_chi2 | CMA-ES | GWO | 30 | 0 | 3.67e+04 | -3.63e+04 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | CMA-ES+TRF | DE | 30 | 0 | 4.88 | -3.02 | 0.171 | 0.512 |
| 2 | delta_chi2 | CMA-ES+TRF | PSO | 30 | 0 | 1.09e+03 | -473 | 0.00171 | 0.012 |
| 2 | delta_chi2 | CMA-ES+TRF | GWO | 30 | 0 | 3.67e+04 | -3.63e+04 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | DE | PSO | 30 | 4.88 | 1.09e+03 | -895 | <1e-4 | 0.000144 |
| 2 | delta_chi2 | DE | GWO | 30 | 4.88 | 3.67e+04 | -3.67e+04 | <1e-4 | <1e-4 |
| 2 | delta_chi2 | PSO | GWO | 30 | 1.09e+03 | 3.67e+04 | -3.36e+04 | <1e-4 | <1e-4 |
| 0.5 | max_fwhm_rel_err | MS-TRF | CMA-ES | 30 | 0.197 | 0.265 | -3.76e-07 | 0.114 | 0.616 |
| 0.5 | max_fwhm_rel_err | MS-TRF | CMA-ES+TRF | 30 | 0.197 | 0.265 | -3.89e-07 | 0.0262 | 0.236 |
| 0.5 | max_fwhm_rel_err | MS-TRF | DE | 30 | 0.197 | 0.523 | -0.195 | 0.012 | 0.145 |
| 0.5 | max_fwhm_rel_err | MS-TRF | PSO | 30 | 0.197 | 1.56 | -0.689 | 0.000773 | 0.0116 |
| 0.5 | max_fwhm_rel_err | MS-TRF | GWO | 30 | 0.197 | 0.9 | -0.808 | 0.00146 | 0.0204 |
| 0.5 | max_fwhm_rel_err | CMA-ES | CMA-ES+TRF | 30 | 0.265 | 0.265 | 0 | 0.215 | 0.858 |
| 0.5 | max_fwhm_rel_err | CMA-ES | DE | 30 | 0.265 | 0.523 | -0.0857 | 0.746 | 1 |
| 0.5 | max_fwhm_rel_err | CMA-ES | PSO | 30 | 0.265 | 1.56 | -0.666 | 0.0137 | 0.145 |
| 0.5 | max_fwhm_rel_err | CMA-ES | GWO | 30 | 0.265 | 0.9 | -0.664 | 0.0879 | 0.616 |
| 0.5 | max_fwhm_rel_err | CMA-ES+TRF | DE | 30 | 0.265 | 0.523 | -0.0247 | 0.792 | 1 |
| 0.5 | max_fwhm_rel_err | CMA-ES+TRF | PSO | 30 | 0.265 | 1.56 | -0.666 | 0.0549 | 0.439 |
| 0.5 | max_fwhm_rel_err | CMA-ES+TRF | GWO | 30 | 0.265 | 0.9 | -0.654 | 0.393 | 1 |
| 0.5 | max_fwhm_rel_err | DE | PSO | 30 | 0.523 | 1.56 | -0.769 | 0.00146 | 0.0204 |
| 0.5 | max_fwhm_rel_err | DE | GWO | 30 | 0.523 | 0.9 | -0.533 | 0.0128 | 0.145 |
| 0.5 | max_fwhm_rel_err | PSO | GWO | 30 | 1.56 | 0.9 | 0.096 | 0.0919 | 0.616 |
| 1 | max_fwhm_rel_err | MS-TRF | CMA-ES | 30 | 0.0573 | 0.0648 | -5.99e-08 | 0.0427 | 0.213 |
| 1 | max_fwhm_rel_err | MS-TRF | CMA-ES+TRF | 30 | 0.0573 | 0.0776 | -6.42e-08 | 0.0197 | 0.118 |
| 1 | max_fwhm_rel_err | MS-TRF | DE | 30 | 0.0573 | 0.145 | -0.0731 | <1e-4 | 0.000791 |
| 1 | max_fwhm_rel_err | MS-TRF | PSO | 30 | 0.0573 | 0.9 | -0.845 | <1e-4 | <1e-4 |
| 1 | max_fwhm_rel_err | MS-TRF | GWO | 30 | 0.0573 | 0.9 | -0.861 | <1e-4 | <1e-4 |
| 1 | max_fwhm_rel_err | CMA-ES | CMA-ES+TRF | 30 | 0.0648 | 0.0776 | 0 | 0.397 | 1 |
| 1 | max_fwhm_rel_err | CMA-ES | DE | 30 | 0.0648 | 0.145 | -0.0517 | 0.0767 | 0.307 |
| 1 | max_fwhm_rel_err | CMA-ES | PSO | 30 | 0.0648 | 0.9 | -0.763 | <1e-4 | 0.000323 |
| 1 | max_fwhm_rel_err | CMA-ES | GWO | 30 | 0.0648 | 0.9 | -0.858 | <1e-4 | 0.000692 |
| 1 | max_fwhm_rel_err | CMA-ES+TRF | DE | 30 | 0.0776 | 0.145 | -0.0192 | 0.612 | 1 |
| 1 | max_fwhm_rel_err | CMA-ES+TRF | PSO | 30 | 0.0776 | 0.9 | -0.476 | 0.000798 | 0.00638 |
| 1 | max_fwhm_rel_err | CMA-ES+TRF | GWO | 30 | 0.0776 | 0.9 | -0.858 | 0.00104 | 0.00727 |
| 1 | max_fwhm_rel_err | DE | PSO | 30 | 0.145 | 0.9 | -0.477 | 0.000189 | 0.0017 |
| 1 | max_fwhm_rel_err | DE | GWO | 30 | 0.145 | 0.9 | -0.821 | <1e-4 | <1e-4 |
| 1 | max_fwhm_rel_err | PSO | GWO | 30 | 0.9 | 0.9 | 3.2e-09 | 0.792 | 1 |
| 2 | max_fwhm_rel_err | MS-TRF | CMA-ES | 30 | 0.032 | 0.0507 | -2.43e-08 | 0.00038 | 0.00418 |
| 2 | max_fwhm_rel_err | MS-TRF | CMA-ES+TRF | 30 | 0.032 | 0.0464 | -1.09e-08 | 0.0277 | 0.139 |
| 2 | max_fwhm_rel_err | MS-TRF | DE | 30 | 0.032 | 0.044 | -0.0091 | 0.031 | 0.139 |
| 2 | max_fwhm_rel_err | MS-TRF | PSO | 30 | 0.032 | 0.9 | -0.871 | <1e-4 | <1e-4 |
| 2 | max_fwhm_rel_err | MS-TRF | GWO | 30 | 0.032 | 0.9 | -0.88 | <1e-4 | <1e-4 |
| 2 | max_fwhm_rel_err | CMA-ES | CMA-ES+TRF | 30 | 0.0507 | 0.0464 | 0 | 0.0125 | 0.0751 |
| 2 | max_fwhm_rel_err | CMA-ES | DE | 30 | 0.0507 | 0.044 | 0.00234 | 0.371 | 1 |
| 2 | max_fwhm_rel_err | CMA-ES | PSO | 30 | 0.0507 | 0.9 | -0.391 | 0.00466 | 0.0373 |
| 2 | max_fwhm_rel_err | CMA-ES | GWO | 30 | 0.0507 | 0.9 | -0.871 | 0.000608 | 0.00608 |
| 2 | max_fwhm_rel_err | CMA-ES+TRF | DE | 30 | 0.0464 | 0.044 | -0.00205 | 0.543 | 1 |
| 2 | max_fwhm_rel_err | CMA-ES+TRF | PSO | 30 | 0.0464 | 0.9 | -0.391 | 0.00466 | 0.0373 |
| 2 | max_fwhm_rel_err | CMA-ES+TRF | GWO | 30 | 0.0464 | 0.9 | -0.873 | 0.000608 | 0.00608 |
| 2 | max_fwhm_rel_err | DE | PSO | 30 | 0.044 | 0.9 | -0.732 | 0.000123 | 0.00148 |
| 2 | max_fwhm_rel_err | DE | GWO | 30 | 0.044 | 0.9 | -0.873 | <1e-4 | <1e-4 |
| 2 | max_fwhm_rel_err | PSO | GWO | 30 | 0.9 | 0.9 | -0.547 | 0.416 | 1 |

## Study 3: absorption edge
### Error distributions, median [IQR]
| eu_true | method | n | Eg err (meV) | |Eg err| (meV) | Eu err (%) | Eu defined |
|---|---|---|---|---|---|---|
| 0.03 | Tangent (conventional) | 30 | +0.4 [-14.1, +18.5] | 17.9 [6.3, 37.7] | +998.8 [+727.1, +2017.3] | 28/30 |
| 0.03 | MS-TRF | 30 | -0.0 [-0.8, +0.7] | 0.8 [0.4, 1.2] | -1.4 [-4.6, +3.4] | 30/30 |
| 0.03 | DE | 30 | -0.0 [-0.8, +0.7] | 0.8 [0.4, 1.2] | -1.4 [-4.6, +3.4] | 30/30 |
| 0.03 | CMA-ES | 30 | -0.0 [-0.8, +0.7] | 0.8 [0.4, 1.2] | -1.4 [-4.6, +3.4] | 30/30 |
| 0.08 | Tangent (conventional) | 30 | +0.4 [-14.1, +18.5] | 17.9 [6.3, 37.7] | +85.0 [+67.1, +113.9] | 30/30 |
| 0.08 | MS-TRF | 30 | +0.1 [-1.2, +1.0] | 1.1 [0.3, 1.4] | -0.3 [-1.6, +1.1] | 30/30 |
| 0.08 | DE | 30 | +0.1 [-1.2, +1.0] | 1.1 [0.3, 1.4] | -0.3 [-1.6, +1.1] | 30/30 |
| 0.08 | CMA-ES | 30 | +0.1 [-1.2, +1.0] | 1.1 [0.3, 1.4] | -0.3 [-1.6, +1.1] | 30/30 |
| 0.15 | Tangent (conventional) | 30 | +0.4 [-14.1, +18.5] | 17.9 [6.3, 37.7] | +24.6 [+17.2, +33.0] | 30/30 |
| 0.15 | MS-TRF | 30 | +0.2 [-1.3, +0.7] | 1.3 [0.3, 1.8] | +0.1 [-0.7, +0.6] | 30/30 |
| 0.15 | DE | 30 | +0.2 [-1.3, +0.7] | 1.3 [0.3, 1.8] | +0.1 [-0.7, +0.6] | 30/30 |
| 0.15 | CMA-ES | 30 | +0.2 [-1.3, +0.7] | 1.3 [0.3, 1.8] | +0.0 [-0.7, +0.6] | 30/30 |

### Pairwise Wilcoxon on absolute errors
| eu_true | metric | a | b | n | median_a | median_b | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|---|---|
| 0.03 | abs_eg_meV | CMA-ES | DE | 30 | 0.789 | 0.789 | 1.76e-07 | 0.952 | 1 |
| 0.03 | abs_eg_meV | CMA-ES | MS-TRF | 30 | 0.789 | 0.789 | 2.46e-08 | 0.477 | 1 |
| 0.03 | abs_eg_meV | CMA-ES | Tangent (conventional) | 30 | 0.789 | 17.9 | -16.7 | <1e-4 | <1e-4 |
| 0.03 | abs_eg_meV | DE | MS-TRF | 30 | 0.789 | 0.789 | -8.03e-08 | 0.626 | 1 |
| 0.03 | abs_eg_meV | DE | Tangent (conventional) | 30 | 0.789 | 17.9 | -16.7 | <1e-4 | <1e-4 |
| 0.03 | abs_eg_meV | MS-TRF | Tangent (conventional) | 30 | 0.789 | 17.9 | -16.7 | <1e-4 | <1e-4 |
| 0.03 | abs_eu_pct | CMA-ES | DE | 30 | 4.17 | 4.17 | 5.14e-06 | 0.229 | 1 |
| 0.03 | abs_eu_pct | CMA-ES | MS-TRF | 30 | 4.17 | 4.17 | -7.75e-08 | 0.968 | 1 |
| 0.03 | abs_eu_pct | CMA-ES | Tangent (conventional) | 28 | 4.17 | 999 | -994 | <1e-4 | <1e-4 |
| 0.03 | abs_eu_pct | DE | MS-TRF | 30 | 4.17 | 4.17 | -5.11e-06 | 0.177 | 1 |
| 0.03 | abs_eu_pct | DE | Tangent (conventional) | 28 | 4.17 | 999 | -994 | <1e-4 | <1e-4 |
| 0.03 | abs_eu_pct | MS-TRF | Tangent (conventional) | 28 | 4.17 | 999 | -994 | <1e-4 | <1e-4 |
| 0.08 | abs_eg_meV | CMA-ES | DE | 30 | 1.13 | 1.12 | -1.55e-07 | 0.808 | 1 |
| 0.08 | abs_eg_meV | CMA-ES | MS-TRF | 30 | 1.13 | 1.12 | 2.76e-08 | 0.952 | 1 |
| 0.08 | abs_eg_meV | CMA-ES | Tangent (conventional) | 30 | 1.13 | 17.9 | -16.7 | <1e-4 | <1e-4 |
| 0.08 | abs_eg_meV | DE | MS-TRF | 30 | 1.12 | 1.12 | 2.83e-07 | 0.952 | 1 |
| 0.08 | abs_eg_meV | DE | Tangent (conventional) | 30 | 1.12 | 17.9 | -16.7 | <1e-4 | <1e-4 |
| 0.08 | abs_eg_meV | MS-TRF | Tangent (conventional) | 30 | 1.12 | 17.9 | -16.7 | <1e-4 | <1e-4 |
| 0.08 | abs_eu_pct | CMA-ES | DE | 30 | 1.24 | 1.24 | 7.74e-08 | 0.808 | 1 |
| 0.08 | abs_eu_pct | CMA-ES | MS-TRF | 30 | 1.24 | 1.24 | -1.3e-07 | 0.792 | 1 |
| 0.08 | abs_eu_pct | CMA-ES | Tangent (conventional) | 30 | 1.24 | 85 | -84.3 | <1e-4 | <1e-4 |
| 0.08 | abs_eu_pct | DE | MS-TRF | 30 | 1.24 | 1.24 | -2.34e-07 | 0.984 | 1 |
| 0.08 | abs_eu_pct | DE | Tangent (conventional) | 30 | 1.24 | 85 | -84.3 | <1e-4 | <1e-4 |
| 0.08 | abs_eu_pct | MS-TRF | Tangent (conventional) | 30 | 1.24 | 85 | -84.3 | <1e-4 | <1e-4 |
| 0.15 | abs_eg_meV | CMA-ES | DE | 30 | 1.31 | 1.32 | -8.77e-07 | 0.516 | 1 |
| 0.15 | abs_eg_meV | CMA-ES | MS-TRF | 30 | 1.31 | 1.32 | -4.13e-08 | 0.57 | 1 |
| 0.15 | abs_eg_meV | CMA-ES | Tangent (conventional) | 30 | 1.31 | 17.9 | -16.5 | <1e-4 | <1e-4 |
| 0.15 | abs_eg_meV | DE | MS-TRF | 30 | 1.32 | 1.32 | 8.27e-07 | 0.855 | 1 |
| 0.15 | abs_eg_meV | DE | Tangent (conventional) | 30 | 1.32 | 17.9 | -16.5 | <1e-4 | <1e-4 |
| 0.15 | abs_eg_meV | MS-TRF | Tangent (conventional) | 30 | 1.32 | 17.9 | -16.5 | <1e-4 | <1e-4 |
| 0.15 | abs_eu_pct | CMA-ES | DE | 30 | 0.707 | 0.707 | 2.65e-06 | 0.516 | 1 |
| 0.15 | abs_eu_pct | CMA-ES | MS-TRF | 30 | 0.707 | 0.707 | -5.61e-08 | 0.221 | 1 |
| 0.15 | abs_eu_pct | CMA-ES | Tangent (conventional) | 30 | 0.707 | 24.6 | -22.8 | <1e-4 | <1e-4 |
| 0.15 | abs_eu_pct | DE | MS-TRF | 30 | 0.707 | 0.707 | -2.52e-06 | 0.164 | 1 |
| 0.15 | abs_eu_pct | DE | Tangent (conventional) | 30 | 0.707 | 24.6 | -22.8 | <1e-4 | <1e-4 |
| 0.15 | abs_eu_pct | MS-TRF | Tangent (conventional) | 30 | 0.707 | 24.6 | -22.8 | <1e-4 | <1e-4 |

## Study 2: whole pattern
### Success at the main budget (30k)
| width_model | method | n | reached_min | recovered | median_max_fwhm_err | median_seconds |
|---|---|---|---|---|---|---|
| free | MS-TRF | 30 | 30/30 | 0/30 | 0.12 | 66.5 |
| free | CMA-ES | 30 | 0/30 | 0/30 | 0.299 | 68.7 |
| free | CMA-ES+TRF | 30 | 26/30 | 0/30 | 0.135 | 57.2 |
| free | DE | 30 | 0/30 | 0/30 | 0.963 | 65.6 |
| free | PSO | 30 | 0/30 | 0/30 | 5.23 | 63.7 |
| free | GWO | 30 | 0/30 | 0/30 | 0.966 | 69.1 |
| shared_eta | MS-TRF | 30 | 30/30 | 4/30 | 0.0803 | 65.5 |
| shared_eta | CMA-ES | 30 | 10/30 | 2/30 | 0.274 | 68.4 |
| shared_eta | CMA-ES+TRF | 30 | 17/30 | 4/30 | 0.113 | 56.2 |
| shared_eta | DE | 30 | 0/30 | 0/30 | 0.845 | 66.1 |
| shared_eta | PSO | 30 | 0/30 | 0/30 | 4.14 | 63.5 |
| shared_eta | GWO | 30 | 0/30 | 0/30 | 1.64 | 68.8 |
| wh | MS-TRF | 30 | 30/30 | 26/30 | 0.0174 | 66.1 |
| wh | CMA-ES | 30 | 13/30 | 17/30 | 0.0229 | 69.2 |
| wh | CMA-ES+TRF | 30 | 29/30 | 25/30 | 0.0174 | 56.6 |
| wh | DE | 30 | 0/30 | 0/30 | 0.298 | 68.2 |
| wh | PSO | 30 | 0/30 | 0/30 | 0.75 | 65.6 |
| wh | GWO | 30 | 0/30 | 0/30 | 0.96 | 48.7 |

### Budget sweep: change from 10k to 30k to 60k
| width_model | method | reached_min 10k (%) | reached_min 30k (%) | reached_min 60k (%) | recovered 10k (%) | recovered 30k (%) | recovered 60k (%) |
|---|---|---|---|---|---|---|---|
| free | CMA-ES | 0 | 0 | 17 | 0 | 0 | 3 |
| free | CMA-ES+TRF | 90 | 87 | 90 | 0 | 0 | 0 |
| free | DE | 0 | 0 | 0 | 0 | 0 | 0 |
| free | GWO | 0 | 0 | 0 | 0 | 0 | 0 |
| free | MS-TRF | 100 | 100 | 100 | 0 | 0 | 0 |
| free | PSO | 0 | 0 | 0 | 0 | 0 | 0 |
| shared_eta | CMA-ES | 0 | 33 | 53 | 0 | 7 | 13 |
| shared_eta | CMA-ES+TRF | 73 | 57 | 63 | 13 | 13 | 13 |
| shared_eta | DE | 0 | 0 | 0 | 0 | 0 | 0 |
| shared_eta | GWO | 0 | 0 | 0 | 0 | 0 | 0 |
| shared_eta | MS-TRF | 100 | 100 | 100 | 13 | 13 | 13 |
| shared_eta | PSO | 0 | 0 | 0 | 0 | 0 | 0 |
| wh | CMA-ES | 0 | 43 | 93 | 0 | 57 | 80 |
| wh | CMA-ES+TRF | 100 | 97 | 97 | 87 | 83 | 83 |
| wh | DE | 0 | 0 | 0 | 0 | 0 | 10 |
| wh | GWO | 0 | 0 | 0 | 0 | 0 | 0 |
| wh | MS-TRF | 100 | 100 | 100 | 87 | 87 | 87 |
| wh | PSO | 0 | 0 | 0 | 0 | 0 | 0 |

### Budget sweep, full table
| width_model | method | budget | n | reached_min | recovered | median_delta_chi2 | median_seconds |
|---|---|---|---|---|---|---|---|
| free | CMA-ES | 10000 | 30 | 0 | 0 | 1.15e+04 | 22.7 |
| free | CMA-ES | 30000 | 30 | 0 | 0 | 159 | 68.7 |
| free | CMA-ES | 60000 | 30 | 0.167 | 0.0333 | 3.35 | 138 |
| free | CMA-ES+TRF | 10000 | 30 | 0.9 | 0 | 7.95e-10 | 20.9 |
| free | CMA-ES+TRF | 30000 | 30 | 0.867 | 0 | 5.77e-10 | 57.2 |
| free | CMA-ES+TRF | 60000 | 30 | 0.9 | 0 | 6.62e-10 | 112 |
| free | DE | 10000 | 30 | 0 | 0 | 1.48e+05 | 21.6 |
| free | DE | 30000 | 30 | 0 | 0 | 1.13e+04 | 65.6 |
| free | DE | 60000 | 30 | 0 | 0 | 522 | 133 |
| free | GWO | 10000 | 30 | 0 | 0 | 5.7e+05 | 22.8 |
| free | GWO | 30000 | 30 | 0 | 0 | 5.75e+05 | 69.1 |
| free | GWO | 60000 | 30 | 0 | 0 | 5.74e+05 | 137 |
| free | MS-TRF | 10000 | 30 | 1 | 0 | 2.8e-10 | 22.2 |
| free | MS-TRF | 30000 | 30 | 1 | 0 | 0 | 66.5 |
| free | MS-TRF | 60000 | 30 | 1 | 0 | 0 | 134 |
| free | PSO | 10000 | 30 | 0 | 0 | 1.8e+05 | 21.2 |
| free | PSO | 30000 | 30 | 0 | 0 | 1.79e+05 | 63.7 |
| free | PSO | 60000 | 30 | 0 | 0 | 1.79e+05 | 126 |
| shared_eta | CMA-ES | 10000 | 30 | 0 | 0 | 7.87e+03 | 22.6 |
| shared_eta | CMA-ES | 30000 | 30 | 0.333 | 0.0667 | 37.5 | 68.4 |
| shared_eta | CMA-ES | 60000 | 30 | 0.533 | 0.133 | 0 | 138 |
| shared_eta | CMA-ES+TRF | 10000 | 30 | 0.733 | 0.133 | 6.82e-11 | 19.9 |
| shared_eta | CMA-ES+TRF | 30000 | 30 | 0.567 | 0.133 | 1.73e-10 | 56.2 |
| shared_eta | CMA-ES+TRF | 60000 | 30 | 0.633 | 0.133 | 1.18e-11 | 110 |
| shared_eta | DE | 10000 | 30 | 0 | 0 | 1.41e+05 | 21.6 |
| shared_eta | DE | 30000 | 30 | 0 | 0 | 9.21e+03 | 66.1 |
| shared_eta | DE | 60000 | 30 | 0 | 0 | 252 | 133 |
| shared_eta | GWO | 10000 | 30 | 0 | 0 | 5.71e+05 | 22.8 |
| shared_eta | GWO | 30000 | 30 | 0 | 0 | 5.71e+05 | 68.8 |
| shared_eta | GWO | 60000 | 30 | 0 | 0 | 5.74e+05 | 138 |
| shared_eta | MS-TRF | 10000 | 30 | 1 | 0.133 | 1.61e-11 | 21.8 |
| shared_eta | MS-TRF | 30000 | 30 | 1 | 0.133 | 7.28e-12 | 65.5 |
| shared_eta | MS-TRF | 60000 | 30 | 1 | 0.133 | 1.82e-12 | 132 |
| shared_eta | PSO | 10000 | 30 | 0 | 0 | 1.85e+05 | 21.2 |
| shared_eta | PSO | 30000 | 30 | 0 | 0 | 1.84e+05 | 63.5 |
| shared_eta | PSO | 60000 | 30 | 0 | 0 | 1.84e+05 | 127 |
| wh | CMA-ES | 10000 | 30 | 0 | 0 | 2.72e+03 | 23.5 |
| wh | CMA-ES | 30000 | 30 | 0.433 | 0.567 | 4.64 | 69.2 |
| wh | CMA-ES | 60000 | 30 | 0.933 | 0.8 | 0 | 138 |
| wh | CMA-ES+TRF | 10000 | 30 | 1 | 0.867 | 2.16e-11 | 20.4 |
| wh | CMA-ES+TRF | 30000 | 30 | 0.967 | 0.833 | 2.48e-11 | 56.6 |
| wh | CMA-ES+TRF | 60000 | 30 | 0.967 | 0.833 | 9.09e-13 | 111 |
| wh | DE | 10000 | 30 | 0 | 0 | 7.64e+04 | 23 |
| wh | DE | 30000 | 30 | 0 | 0 | 3.99e+03 | 68.2 |
| wh | DE | 60000 | 30 | 0 | 0.1 | 205 | 135 |
| wh | GWO | 10000 | 30 | 0 | 0 | 5.58e+05 | 19.7 |
| wh | GWO | 30000 | 30 | 0 | 0 | 5.73e+05 | 48.7 |
| wh | GWO | 60000 | 30 | 0 | 0 | 5.71e+05 | 94.3 |
| wh | MS-TRF | 10000 | 30 | 1 | 0.867 | 1.23e-11 | 22.1 |
| wh | MS-TRF | 30000 | 30 | 1 | 0.867 | 8.19e-12 | 66.1 |
| wh | MS-TRF | 60000 | 30 | 1 | 0.867 | 7.05e-12 | 132 |
| wh | PSO | 10000 | 30 | 0 | 0 | 9.32e+04 | 22 |
| wh | PSO | 30000 | 30 | 0 | 0 | 9.28e+04 | 65.6 |
| wh | PSO | 60000 | 30 | 0 | 0 | 9.28e+04 | 131 |

### Friedman across methods (main budget)
| width_model | metric | n_seeds | chi2_F | p | p_holm |
|---|---|---|---|---|---|
| free | delta_chi2 | 30 | 149 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | 30 | 147 | <1e-4 | <1e-4 |
| wh | delta_chi2 | 30 | 148 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | 30 | 124 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | 30 | 122 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | 30 | 127 | <1e-4 | <1e-4 |

### Pairwise Wilcoxon (Holm within width model and metric)
| width_model | metric | a | b | n | median_a | median_b | median_diff | p | p_holm |
|---|---|---|---|---|---|---|---|---|---|
| free | delta_chi2 | MS-TRF | CMA-ES | 30 | 0 | 159 | -159 | <1e-4 | <1e-4 |
| free | delta_chi2 | MS-TRF | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.0431 | 0.0431 |
| free | delta_chi2 | MS-TRF | DE | 30 | 0 | 1.13e+04 | -1.13e+04 | <1e-4 | <1e-4 |
| free | delta_chi2 | MS-TRF | PSO | 30 | 0 | 1.79e+05 | -1.79e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | MS-TRF | GWO | 30 | 0 | 5.75e+05 | -5.75e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES | CMA-ES+TRF | 30 | 159 | 0 | 151 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES | DE | 30 | 159 | 1.13e+04 | -1.11e+04 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES | PSO | 30 | 159 | 1.79e+05 | -1.79e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES | GWO | 30 | 159 | 5.75e+05 | -5.75e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES+TRF | DE | 30 | 0 | 1.13e+04 | -1.13e+04 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES+TRF | PSO | 30 | 0 | 1.79e+05 | -1.79e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | CMA-ES+TRF | GWO | 30 | 0 | 5.75e+05 | -5.75e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | DE | PSO | 30 | 1.13e+04 | 1.79e+05 | -1.67e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | DE | GWO | 30 | 1.13e+04 | 5.75e+05 | -5.66e+05 | <1e-4 | <1e-4 |
| free | delta_chi2 | PSO | GWO | 30 | 1.79e+05 | 5.75e+05 | -4.18e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | MS-TRF | CMA-ES | 30 | 0 | 37.5 | -37.5 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | MS-TRF | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.00147 | 0.00147 |
| shared_eta | delta_chi2 | MS-TRF | DE | 30 | 0 | 9.21e+03 | -9.21e+03 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | MS-TRF | PSO | 30 | 0 | 1.84e+05 | -1.84e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | MS-TRF | GWO | 30 | 0 | 5.71e+05 | -5.71e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES | CMA-ES+TRF | 30 | 37.5 | 0 | 0.628 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES | DE | 30 | 37.5 | 9.21e+03 | -9.19e+03 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES | PSO | 30 | 37.5 | 1.84e+05 | -1.84e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES | GWO | 30 | 37.5 | 5.71e+05 | -5.71e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES+TRF | DE | 30 | 0 | 9.21e+03 | -9.21e+03 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES+TRF | PSO | 30 | 0 | 1.84e+05 | -1.84e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | CMA-ES+TRF | GWO | 30 | 0 | 5.71e+05 | -5.71e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | DE | PSO | 30 | 9.21e+03 | 1.84e+05 | -1.75e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | DE | GWO | 30 | 9.21e+03 | 5.71e+05 | -5.61e+05 | <1e-4 | <1e-4 |
| shared_eta | delta_chi2 | PSO | GWO | 30 | 1.84e+05 | 5.71e+05 | -3.76e+05 | <1e-4 | <1e-4 |
| wh | delta_chi2 | MS-TRF | CMA-ES | 30 | 0 | 4.64 | -4.64 | <1e-4 | <1e-4 |
| wh | delta_chi2 | MS-TRF | CMA-ES+TRF | 30 | 0 | 0 | 0 | 0.317 | 0.317 |
| wh | delta_chi2 | MS-TRF | DE | 30 | 0 | 3.99e+03 | -3.99e+03 | <1e-4 | <1e-4 |
| wh | delta_chi2 | MS-TRF | PSO | 30 | 0 | 9.28e+04 | -9.28e+04 | <1e-4 | <1e-4 |
| wh | delta_chi2 | MS-TRF | GWO | 30 | 0 | 5.73e+05 | -5.73e+05 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES | CMA-ES+TRF | 30 | 4.64 | 0 | 4.18 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES | DE | 30 | 4.64 | 3.99e+03 | -3.8e+03 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES | PSO | 30 | 4.64 | 9.28e+04 | -9.28e+04 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES | GWO | 30 | 4.64 | 5.73e+05 | -5.73e+05 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES+TRF | DE | 30 | 0 | 3.99e+03 | -3.97e+03 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES+TRF | PSO | 30 | 0 | 9.28e+04 | -9.28e+04 | <1e-4 | <1e-4 |
| wh | delta_chi2 | CMA-ES+TRF | GWO | 30 | 0 | 5.73e+05 | -5.73e+05 | <1e-4 | <1e-4 |
| wh | delta_chi2 | DE | PSO | 30 | 3.99e+03 | 9.28e+04 | -8.94e+04 | <1e-4 | <1e-4 |
| wh | delta_chi2 | DE | GWO | 30 | 3.99e+03 | 5.73e+05 | -5.68e+05 | <1e-4 | <1e-4 |
| wh | delta_chi2 | PSO | GWO | 30 | 9.28e+04 | 5.73e+05 | -4.75e+05 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | MS-TRF | CMA-ES | 30 | 0.12 | 0.299 | -0.196 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | MS-TRF | CMA-ES+TRF | 30 | 0.12 | 0.135 | 9.95e-08 | 0.871 | 0.871 |
| free | max_fwhm_rel_err | MS-TRF | DE | 30 | 0.12 | 0.963 | -0.845 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | MS-TRF | PSO | 30 | 0.12 | 5.23 | -5.12 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | MS-TRF | GWO | 30 | 0.12 | 0.966 | -0.91 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | CMA-ES | CMA-ES+TRF | 30 | 0.299 | 0.135 | 0.164 | <1e-4 | 0.000189 |
| free | max_fwhm_rel_err | CMA-ES | DE | 30 | 0.299 | 0.963 | -0.639 | <1e-4 | 0.000176 |
| free | max_fwhm_rel_err | CMA-ES | PSO | 30 | 0.299 | 5.23 | -4.96 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | CMA-ES | GWO | 30 | 0.299 | 0.966 | -0.754 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | CMA-ES+TRF | DE | 30 | 0.135 | 0.963 | -0.845 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | CMA-ES+TRF | PSO | 30 | 0.135 | 5.23 | -4.99 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | CMA-ES+TRF | GWO | 30 | 0.135 | 0.966 | -0.906 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | DE | PSO | 30 | 0.963 | 5.23 | -3.92 | <1e-4 | <1e-4 |
| free | max_fwhm_rel_err | DE | GWO | 30 | 0.963 | 0.966 | -0.182 | 0.114 | 0.228 |
| free | max_fwhm_rel_err | PSO | GWO | 30 | 5.23 | 0.966 | 3.51 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | MS-TRF | CMA-ES | 30 | 0.0803 | 0.274 | -0.207 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | MS-TRF | CMA-ES+TRF | 30 | 0.0803 | 0.113 | -2.67e-07 | 0.00123 | 0.00493 |
| shared_eta | max_fwhm_rel_err | MS-TRF | DE | 30 | 0.0803 | 0.845 | -0.787 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | MS-TRF | PSO | 30 | 0.0803 | 4.14 | -4.03 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | MS-TRF | GWO | 30 | 0.0803 | 1.64 | -1.54 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | CMA-ES | CMA-ES+TRF | 30 | 0.274 | 0.113 | 0.00679 | 0.00619 | 0.0153 |
| shared_eta | max_fwhm_rel_err | CMA-ES | DE | 30 | 0.274 | 0.845 | -0.541 | 0.00538 | 0.0153 |
| shared_eta | max_fwhm_rel_err | CMA-ES | PSO | 30 | 0.274 | 4.14 | -3.39 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | CMA-ES | GWO | 30 | 0.274 | 1.64 | -0.912 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | CMA-ES+TRF | DE | 30 | 0.113 | 0.845 | -0.682 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | CMA-ES+TRF | PSO | 30 | 0.113 | 4.14 | -3.7 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | CMA-ES+TRF | GWO | 30 | 0.113 | 1.64 | -1.24 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | DE | PSO | 30 | 0.845 | 4.14 | -3.41 | <1e-4 | <1e-4 |
| shared_eta | max_fwhm_rel_err | DE | GWO | 30 | 0.845 | 1.64 | -0.646 | <1e-4 | 0.000495 |
| shared_eta | max_fwhm_rel_err | PSO | GWO | 30 | 4.14 | 1.64 | 2.22 | 0.00511 | 0.0153 |
| wh | max_fwhm_rel_err | MS-TRF | CMA-ES | 30 | 0.0174 | 0.0229 | -0.000177 | 0.0293 | 0.088 |
| wh | max_fwhm_rel_err | MS-TRF | CMA-ES+TRF | 30 | 0.0174 | 0.0174 | -2.68e-09 | 0.503 | 0.503 |
| wh | max_fwhm_rel_err | MS-TRF | DE | 30 | 0.0174 | 0.298 | -0.282 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | MS-TRF | PSO | 30 | 0.0174 | 0.75 | -0.725 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | MS-TRF | GWO | 30 | 0.0174 | 0.96 | -0.948 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | CMA-ES | CMA-ES+TRF | 30 | 0.0229 | 0.0174 | 1.29e-06 | 0.114 | 0.228 |
| wh | max_fwhm_rel_err | CMA-ES | DE | 30 | 0.0229 | 0.298 | -0.262 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | CMA-ES | PSO | 30 | 0.0229 | 0.75 | -0.685 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | CMA-ES | GWO | 30 | 0.0229 | 0.96 | -0.948 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | CMA-ES+TRF | DE | 30 | 0.0174 | 0.298 | -0.28 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | CMA-ES+TRF | PSO | 30 | 0.0174 | 0.75 | -0.725 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | CMA-ES+TRF | GWO | 30 | 0.0174 | 0.96 | -0.948 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | DE | PSO | 30 | 0.298 | 0.75 | -0.428 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | DE | GWO | 30 | 0.298 | 0.96 | -0.673 | <1e-4 | <1e-4 |
| wh | max_fwhm_rel_err | PSO | GWO | 30 | 0.75 | 0.96 | -0.525 | <1e-4 | <1e-4 |

## Summary tables (median [IQR])
```

STUDY 4  XRD misspecification  (better of CMA-ES+TRF and MS-TRF per dataset, 30k evals; signed relative errors in %)
     scenario fit_type  n                   ZnO D                PbS D                 ZnO eps              PbS eps
     S0 clean    naive 30       -0.3 [-3.2, +5.0]    +0.3 [-1.7, +2.1]       -1.5 [-7.4, +7.9]    +0.2 [-3.4, +4.2]
      S1 hump    naive 30      +4.6 [+1.2, +10.1]    -8.9 [-9.9, -6.9]    +19.1 [+12.7, +27.4] -21.5 [-24.7, -18.0]
      S1 hump   remedy 30       -0.2 [-2.4, +3.5]    -1.9 [-3.3, -0.6]       +1.6 [-4.4, +8.3]    -3.5 [-6.6, -0.3]
S2 instrument    naive 30     -11.4 [-14.4, -9.9]    -3.0 [-5.1, -1.9]      -7.4 [-13.7, -2.0]    -1.0 [-4.9, +2.3]
S2 instrument   remedy 30       +0.5 [-3.4, +2.5]    +0.5 [-1.7, +1.8]       +0.0 [-6.6, +5.5]    +1.2 [-2.7, +4.6]
S3 anisotropy    naive 30 +733.3 [+713.9, +733.3]    -0.3 [-1.8, +1.3]    +90.0 [+88.2, +92.4]    -0.5 [-4.8, +1.9]
S3 anisotropy   remedy 30       -0.5 [-4.3, +5.3]    +0.4 [-1.3, +1.8]       +0.4 [-6.4, +7.7]    +0.7 [-3.8, +3.0]
 S4 asymmetry    naive 30       -0.9 [-2.6, +3.3]    -0.6 [-1.7, +1.3]       +3.4 [-1.9, +9.6]    +3.0 [+0.1, +6.4]
  S5 combined    naive 30 +481.5 [+377.2, +720.9] -14.6 [-16.1, -13.3] +118.7 [+112.5, +128.1] -27.9 [-30.5, -23.8]
  S5 combined   remedy 30       +5.2 [-0.8, +9.7]    -1.6 [-3.5, +0.4]     +13.5 [+6.7, +22.0]    +1.0 [-3.3, +4.8]
     scenario fit_type  n        ZnO(103) FWHM     PbS(400) FWHM         deviance/dof     seconds flagged (> 1.0829) D/eps at bound D at 500 nm
     S0 clean    naive 30    -0.5 [-1.1, +1.2] -0.1 [-0.8, +0.9] 1.004 [0.976, 1.029] 67 [66, 68]               0/30           0/30        0/30
      S1 hump    naive 30    +6.5 [+5.5, +8.2] -5.0 [-5.8, -4.4] 2.246 [2.207, 2.281] 67 [66, 68]              30/30           0/30        0/30
      S1 hump   remedy 30    +0.6 [-1.0, +1.8] -0.7 [-1.4, +0.1] 1.030 [1.005, 1.052] 68 [67, 69]               2/30           0/30        0/30
S2 instrument    naive 30    +3.6 [+2.2, +5.0] +1.2 [+0.2, +1.9] 1.002 [0.979, 1.036] 67 [66, 67]               0/30           0/30        0/30
S2 instrument   remedy 30    +0.0 [-1.4, +1.5] +0.3 [-0.7, +1.1] 1.002 [0.979, 1.036] 72 [71, 72]               0/30           0/30        0/30
S3 anisotropy    naive 30    -3.5 [-4.3, -2.2] -0.3 [-0.9, +0.7] 1.522 [1.506, 1.560] 67 [66, 68]              30/30          22/30       22/30
S3 anisotropy   remedy 30    +0.2 [-1.5, +1.8] -0.2 [-0.7, +1.0] 1.001 [0.983, 1.030] 67 [66, 67]               0/30           0/30        0/30
 S4 asymmetry    naive 30    +2.0 [+0.8, +3.2] +1.5 [+1.1, +2.3] 2.106 [2.067, 2.132] 67 [66, 67]              30/30           0/30        0/30
  S5 combined    naive 30 +13.4 [+11.7, +15.0] -4.1 [-4.7, -3.2] 3.810 [3.752, 3.834] 67 [66, 67]              30/30           8/30        8/30
  S5 combined   remedy 30    +4.1 [+3.0, +5.8] +1.1 [+0.5, +1.7] 1.909 [1.884, 1.923] 71 [71, 72]              30/30           0/30        0/30

STUDY 5  Absorption-edge misspecification  (MS-TRF, 8k evals; tangents have no chi2)
   scenario       fit_type  n            Eg err (meV)       |Eg err| (meV)                Eu err (%)            red. chi2 Eu defined flagged (> MC 99 %)
   E0 clean        tangent 30     +0.4 [-14.1, +18.5]     17.9 [6.3, 37.7]     +85.0 [+67.1, +113.9]                    -      30/30                   -
   E0 clean     joint_base 30       +0.1 [-1.2, +1.0]       1.1 [0.3, 1.4]         -0.3 [-1.6, +1.1]    1.00 [0.93, 1.07]      30/30                0/30
 E1 exciton        tangent 30     +0.3 [-24.5, +18.5]     22.7 [6.9, 43.4]       +0.8 [-12.0, +34.1]                    -      30/30                   -
 E1 exciton     joint_base 30    -46.3 [-54.5, -42.8]    46.3 [42.8, 54.5]      +58.4 [+43.4, +68.6] 12.27 [11.92, 12.46]      30/30               30/30
 E1 exciton joint_extended 30       +0.1 [-0.9, +1.2]       1.0 [0.5, 1.8]         -0.7 [-4.2, +3.8]    0.99 [0.93, 1.07]      30/30                0/30
 E2 fringes        tangent 30    +53.6 [+48.4, +65.3]    53.6 [48.4, 65.3]   +200.3 [+171.6, +219.1]                    -      30/30                   -
 E2 fringes     joint_base 30    +13.4 [+12.0, +14.2]    13.4 [12.0, 14.2]      +71.7 [+70.0, +72.6]    2.93 [2.75, 3.07]      30/30               30/30
 E3 scatter        tangent 30  +105.3 [+79.2, +116.6]  105.3 [79.2, 116.6]      +78.2 [+68.2, +97.8]                    -      30/30                   -
 E3 scatter     joint_base 30       +8.2 [+7.0, +9.0]       8.2 [7.0, 9.0]      +63.5 [+62.2, +64.4]    2.53 [2.41, 2.68]      30/30               30/30
 E3 scatter joint_extended 30       -0.0 [-0.9, +0.9]       0.9 [0.3, 1.3]         +0.6 [-1.5, +2.2]    1.00 [0.94, 1.08]      30/30                0/30
E4 indirect        tangent 30 +555.1 [+550.9, +558.4] 555.1 [550.9, 558.4]   +193.2 [+188.9, +203.1]                    -      30/30                   -
E4 indirect     tangent_m2 30   -87.4 [-222.8, -62.6]   87.4 [62.6, 222.8] +1090.9 [+436.2, +2395.5]                    -      11/30                   -
E4 indirect     joint_m0.5 30 +499.2 [+494.8, +501.3] 499.2 [494.8, 501.3]   +188.3 [+184.9, +192.8]    4.23 [4.02, 4.51]      30/30               30/30
E4 indirect       joint_m2 30       -0.3 [-2.0, +2.1]       2.2 [1.0, 3.6]       +1.2 [-18.6, +11.4]    1.00 [0.94, 1.08]      30/30                0/30

E4: BIC selects m = 2 in 30/30 seeds
BIC(m=0.5) - BIC(m=2): median 636 min 495
```

Figures: figures\full
