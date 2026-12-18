# Streams check: tables

Old = results/full (shared stream), new = results/revision (independent streams). Different datasets, same generator settings, 30 seeds each. Ties in delta below 0.001 count as ties (as in analyze_full.py).

## Study 1: per separation and method
| separation_fwhm | method | reached_min_old | recovered_old | n_old | median_worst_fwhm_err_pct_old | reached_min_new | recovered_new | n_new | median_worst_fwhm_err_pct_new | reached_min_p | reached_min_p_holm | recovered_p | recovered_p_holm | d_worst_fwhm_err_pct |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | MS-TRF | 30 | 0 | 30 | 19.7 | 29 | 1 | 30 | 30.3 | 1 | 1 | 1 | 1 | 10.6 |
| 0.5 | CMA-ES | 17 | 0 | 30 | 26.5 | 20 | 1 | 30 | 23 | 0.596 | 1 | 1 | 1 | -3.46 |
| 0.5 | CMA-ES+TRF | 18 | 0 | 30 | 26.5 | 19 | 2 | 30 | 39.5 | 1 | 1 | 0.492 | 1 | 13 |
| 0.5 | DE | 1 | 0 | 30 | 52.3 | 2 | 0 | 30 | 60.4 | 1 | 1 | 1 | 1 | 8.09 |
| 0.5 | PSO | 4 | 0 | 30 | 156 | 1 | 0 | 30 | 134 | 0.353 | 1 | 1 | 1 | -22 |
| 0.5 | GWO | 0 | 0 | 30 | 90 | 0 | 0 | 30 | 90 | 1 | 1 | 1 | 1 | 2.12e-09 |
| 1 | MS-TRF | 30 | 11 | 30 | 5.73 | 30 | 15 | 30 | 4.91 | 1 | 1 | 0.435 | 1 | -0.815 |
| 1 | CMA-ES | 25 | 10 | 30 | 6.48 | 20 | 12 | 30 | 7.61 | 0.233 | 1 | 0.789 | 1 | 1.13 |
| 1 | CMA-ES+TRF | 23 | 9 | 30 | 7.76 | 23 | 12 | 30 | 6.56 | 1 | 1 | 0.589 | 1 | -1.2 |
| 1 | DE | 0 | 5 | 30 | 14.5 | 0 | 2 | 30 | 18.1 | 1 | 1 | 0.424 | 1 | 3.55 |
| 1 | PSO | 5 | 3 | 30 | 90 | 4 | 5 | 30 | 90 | 1 | 1 | 0.706 | 1 | 0 |
| 1 | GWO | 0 | 0 | 30 | 90 | 0 | 0 | 30 | 90 | 1 | 1 | 1 | 1 | -8.05e-08 |
| 2 | MS-TRF | 30 | 22 | 30 | 3.2 | 30 | 26 | 30 | 3.49 | 1 | 1 | 0.333 | 1 | 0.29 |
| 2 | CMA-ES | 23 | 15 | 30 | 5.07 | 26 | 23 | 30 | 3.72 | 0.506 | 1 | 0.0596 | 1 | -1.35 |
| 2 | CMA-ES+TRF | 24 | 16 | 30 | 4.64 | 25 | 22 | 30 | 3.7 | 1 | 1 | 0.18 | 1 | -0.934 |
| 2 | DE | 1 | 17 | 30 | 4.4 | 1 | 8 | 30 | 7.1 | 1 | 1 | 0.0352 | 0.634 | 2.7 |
| 2 | PSO | 7 | 6 | 30 | 90 | 8 | 6 | 30 | 55.9 | 1 | 1 | 1 | 1 | -34.1 |
| 2 | GWO | 0 | 0 | 30 | 90 | 0 | 0 | 30 | 90 | 1 | 1 | 1 | 1 | 3.97e-08 |

## Study 2 at 30k: per width model and method (reached_min_* use the 30k-only reference; reached_min_paper_def = old run, reference over all budgets)
| width_model | method | reached_min_old | recovered_old | n_old | median_worst_fwhm_err_pct_old | reached_min_new | recovered_new | n_new | median_worst_fwhm_err_pct_new | reached_min_p | reached_min_p_holm | recovered_p | recovered_p_holm | d_worst_fwhm_err_pct | reached_min_paper_def |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| free | MS-TRF | 30 | 0 | 30 | 12 | 30 | 1 | 30 | 14.5 | 1 | 1 | 1 | 1 | 2.56 | 30 |
| free | CMA-ES | 0 | 0 | 30 | 29.9 | 0 | 0 | 30 | 36.9 | 1 | 1 | 1 | 1 | 7.03 | 0 |
| free | CMA-ES+TRF | 26 | 0 | 30 | 13.5 | 23 | 1 | 30 | 16.2 | 0.506 | 1 | 1 | 1 | 2.66 | 26 |
| free | DE | 0 | 0 | 30 | 96.3 | 0 | 0 | 30 | 99.7 | 1 | 1 | 1 | 1 | 3.36 | 0 |
| free | PSO | 0 | 0 | 30 | 523 | 0 | 0 | 30 | 511 | 1 | 1 | 1 | 1 | -12.1 | 0 |
| free | GWO | 0 | 0 | 30 | 96.6 | 0 | 0 | 30 | 96.6 | 1 | 1 | 1 | 1 | -0.00346 | 0 |
| shared_eta | MS-TRF | 30 | 4 | 30 | 8.03 | 30 | 5 | 30 | 7.63 | 1 | 1 | 1 | 1 | -0.401 | 30 |
| shared_eta | CMA-ES | 10 | 2 | 30 | 27.4 | 12 | 4 | 30 | 15.6 | 0.789 | 1 | 0.671 | 1 | -11.8 | 10 |
| shared_eta | CMA-ES+TRF | 17 | 4 | 30 | 11.3 | 19 | 5 | 30 | 9.23 | 0.792 | 1 | 1 | 1 | -2.11 | 17 |
| shared_eta | DE | 0 | 0 | 30 | 84.5 | 0 | 0 | 30 | 93.5 | 1 | 1 | 1 | 1 | 9.01 | 0 |
| shared_eta | PSO | 0 | 0 | 30 | 414 | 0 | 0 | 30 | 509 | 1 | 1 | 1 | 1 | 95.2 | 0 |
| shared_eta | GWO | 0 | 0 | 30 | 164 | 0 | 0 | 30 | 96.6 | 1 | 1 | 1 | 1 | -67.4 | 0 |
| wh | MS-TRF | 30 | 26 | 30 | 1.74 | 30 | 25 | 30 | 1.88 | 1 | 1 | 1 | 1 | 0.138 | 30 |
| wh | CMA-ES | 13 | 17 | 30 | 2.29 | 11 | 13 | 30 | 3.58 | 0.792 | 1 | 0.439 | 1 | 1.29 | 13 |
| wh | CMA-ES+TRF | 29 | 25 | 30 | 1.74 | 24 | 19 | 30 | 2.13 | 0.103 | 1 | 0.143 | 1 | 0.385 | 29 |
| wh | DE | 0 | 0 | 30 | 29.8 | 0 | 0 | 30 | 28 | 1 | 1 | 1 | 1 | -1.87 | 0 |
| wh | PSO | 0 | 0 | 30 | 75 | 0 | 0 | 30 | 72.2 | 1 | 1 | 1 | 1 | -2.81 | 0 |
| wh | GWO | 0 | 0 | 30 | 96 | 0 | 0 | 30 | 724 | 1 | 1 | 1 | 1 | 628 | 0 |

## Study 2 WH: size and strain errors (%)
| method | n old | ZnO_D median abs err % old | ZnO_D median signed % old | PbS_D median abs err % old | PbS_D median signed % old | ZnO_eps median abs err % old | ZnO_eps median signed % old | PbS_eps median abs err % old | PbS_eps median signed % old | n new | ZnO_D median abs err % new | ZnO_D median signed % new | PbS_D median abs err % new | PbS_D median signed % new | ZnO_eps median abs err % new | ZnO_eps median signed % new | PbS_eps median abs err % new | PbS_eps median signed % new |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| MS-TRF | 30 | 4.73 | -0.256 | 1.87 | 0.286 | 7.63 | -1.48 | 4.09 | 0.177 | 30 | 3.45 | -1.75 | 1.51 | 0.434 | 7.41 | -2.71 | 2.72 | 1.15 |
| CMA-ES | 30 | 6.14 | 4.9 | 1.68 | 0.556 | 11.1 | 8.84 | 4.24 | 0.49 | 30 | 3.59 | 1.61 | 2.24 | 1.6 | 7.09 | 4.35 | 3.89 | 3.37 |
| CMA-ES+TRF | 30 | 4.73 | -0.256 | 1.87 | 0.286 | 7.63 | -1.48 | 4.09 | 0.177 | 30 | 3.54 | -0.886 | 1.75 | 1.01 | 6.66 | -2.17 | 3.6 | 1.26 |
| DE | 30 | 98 | 98 | 369 | 369 | 56.3 | 23.8 | 137 | 137 | 30 | 171 | 171 | 408 | 408 | 53.4 | 46.1 | 131 | 131 |
| PSO | 30 | 88.7 | 88.7 | 41.2 | 16.6 | 100 | -100 | 100 | -46.8 | 30 | 45.1 | 43 | 34 | 9.47 | 100 | -100 | 100 | -47 |
| GWO | 30 | 98 | 71.4 | 90 | -27.1 | 100 | -100 | 99.9 | -99.9 | 30 | 95 | -91.7 | 90 | -27.5 | 100 | -100 | 100 | -100 |
| MS-TRF + CMA-ES+TRF | 60 | 4.73 | -0.256 | 1.87 | 0.286 | 7.63 | -1.48 | 4.09 | 0.177 | 60 | 3.47 | -1.34 | 1.59 | 0.81 | 6.86 | -2.5 | 2.98 | 1.18 |

## study1: Friedman across methods
| separation_fwhm | metric | chi2_F_old | p_holm_old | chi2_F_new | p_holm_new |
|---|---|---|---|---|---|
| 0.5 | delta_chi2 | 127 | <1e-4 | 123 | <1e-4 |
| 1 | delta_chi2 | 120 | <1e-4 | 120 | <1e-4 |
| 2 | delta_chi2 | 112 | <1e-4 | 114 | <1e-4 |
| 0.5 | max_fwhm_rel_err | 30.3 | <1e-4 | 54.7 | <1e-4 |
| 1 | max_fwhm_rel_err | 68.2 | <1e-4 | 52.2 | <1e-4 |
| 2 | max_fwhm_rel_err | 58.3 | <1e-4 | 59.9 | <1e-4 |

## study2_30k: Friedman across methods
| width_model | metric | chi2_F_old | p_holm_old | chi2_F_new | p_holm_new |
|---|---|---|---|---|---|
| free | delta_chi2 | 149 | <1e-4 | 149 | <1e-4 |
| shared_eta | delta_chi2 | 147 | <1e-4 | 145 | <1e-4 |
| wh | delta_chi2 | 148 | <1e-4 | 145 | <1e-4 |
| free | max_fwhm_rel_err | 124 | <1e-4 | 124 | <1e-4 |
| shared_eta | max_fwhm_rel_err | 122 | <1e-4 | 110 | <1e-4 |
| wh | max_fwhm_rel_err | 127 | <1e-4 | 105 | <1e-4 |

## Study 2: MS-TRF vs CMA-ES+TRF on delta (old)
| width_model | median_a | median_b | median_diff | p | p_holm |
|---|---|---|---|---|---|
| free | 0 | 0 | 0 | 0.0431 | 0.0431 |
| shared_eta | 0 | 0 | 0 | 0.00147 | 0.00147 |
| wh | 0 | 0 | 0 | 0.317 | 0.317 |

## Study 2: MS-TRF vs CMA-ES+TRF on delta (new)
| width_model | median_a | median_b | median_diff | p | p_holm |
|---|---|---|---|---|---|
| free | 0 | 0 | 0 | 0.018 | 0.018 |
| shared_eta | 0 | 0 | 0 | 0.00335 | 0.00335 |
| wh | 0 | 0 | 0 | 0.0277 | 0.0277 |

## Pairwise Wilcoxon (Holm p < 0.05): old vs new sets of significant pairs
| study | metric | significant_old | significant_new | same | only_old | only_new |
|---|---|---|---|---|---|---|
| study1 | delta_chi2 | 37 | 39 | 37 |  | 2.0 CMA-ES vs DE (a<b); 2.0 CMA-ES+TRF vs DE (a<b) |
| study1 | max_fwhm_rel_err | 21 | 25 | 18 | 1.0 CMA-ES vs GWO (a<b); 1.0 CMA-ES vs PSO (a<b); 2.0 MS-TRF vs CMA-ES (a<b) | 0.5 CMA-ES vs GWO (a<b); 0.5 CMA-ES vs PSO (a<b); 0.5 CMA-ES+TRF vs GWO (a<b); 0.5 CMA-ES+TRF vs PSO (a<b); 0.5 DE vs GWO (a<b); 2.0 CMA-ES vs DE (a<b); 2.0 MS-TRF vs DE (a<b) |
| study1 | MS-TRF significantly worse than another method (old) | 0 |  |  |  |  |
| study1 | MS-TRF significantly worse than another method (new) |  | 0 |  |  |  |
| study2_30k | delta_chi2 | 44 | 45 | 44 |  | wh MS-TRF vs CMA-ES+TRF (a~b) |
| study2_30k | max_fwhm_rel_err | 40 | 35 | 34 | free CMA-ES vs DE (a<b); shared_eta CMA-ES vs CMA-ES+TRF (a>b); shared_eta CMA-ES vs DE (a<b); shared_eta DE vs GWO (a<b); wh CMA-ES vs DE (a<b); wh CMA-ES+TRF vs DE (a<b) | wh MS-TRF vs CMA-ES (a<b) |
| study2_30k | MS-TRF significantly worse than another method (old) | 0 |  |  |  |  |
| study2_30k | MS-TRF significantly worse than another method (new) |  | 0 |  |  |  |

## Wall time per fit (median s; new study 2 = resumed run only, mains power)
| study | method | old_median_s | new_median_s |
|---|---|---|---|
| study1 | MS-TRF | 2.85 | 4.46 |
| study1 | CMA-ES | 3.92 | 6.16 |
| study1 | CMA-ES+TRF | 3.2 | 5.07 |
| study1 | DE | 3.42 | 5.2 |
| study1 | PSO | 2.08 | 3.4 |
| study1 | GWO | 2.71 | 4.36 |
| study2_30k | MS-TRF | 66 | 66.3 |
| study2_30k | CMA-ES | 68.8 | 68.7 |
| study2_30k | CMA-ES+TRF | 56.7 | 56.6 |
| study2_30k | DE | 66.6 | 66.9 |
| study2_30k | PSO | 64.4 | 64.6 |
| study2_30k | GWO | 68.1 | 67.9 |

## New information from the side files
| study | condition | MS-TRF restarts median [min, max] | MS-TRF evals per restart (median) | CMA-ES+TRF evals_used median [min, max] | CMA-ES+TRF budget used (median %) | CMA-ES+TRF IPOP restarts (median) | CMA-ES IPOP restarts median [max]; largest pop. |
|---|---|---|---|---|---|---|---|
| study1 | 0.5 | 25 [5, 40] | 600 | 12036 [12021, 12459] | 80.2 | 1 | 2 [2]; 22 |
| study1 | 1.0 | 32 [5, 46] | 469 | 12023 [12020, 12543] | 80.2 | 1 | 2 [2]; 22 |
| study1 | 2.0 | 42 [28, 53] | 361 | 12021 [12020, 12382] | 80.1 | 2 | 2 [3]; 44 |
| study2_30k | free | 12 [7, 16] | 2500 | 25116 [24600, 25682] | 83.7 | 1 | 1 [1]; 16 |
| study2_30k | shared_eta | 19 [13, 22] | 1579 | 24480 [24192, 29328] | 81.6 | 1 | 1 [1]; 15 |
| study2_30k | wh | 21 [16, 25] | 1429 | 24495 [24115, 26394] | 81.7 | 1 | 1 [1]; 14 |
