# GLMM refit: recoded region match and sample random effect

## Aim

Preflight round 3 found that `region_match` in the Figure 2 human model was a substring test, true for two studies (DATA-101), and that the model treated the 792 configuration rows per human sample (288 per mouse sample) as independent, with only a study random intercept (STAT-101). We refit the subclass-level ordered beta GLMM to test whether the Figure 2C to 2E estimates and stars change.

## Methods

We copied `model_performance_aggregated.R` and `model_functions.R` from evaluation_summary.nf (commit in `bin_published/SOURCE_COMMIT`) unchanged into `bin_published/`. `refit.R` repeats their preprocessing, formula, ordbeta family, optimiser settings and emmeans pins (threshold 0; subsample_ref 100 in human and 500 in mouse, as in the published params), fits the subclass key only, and overrides `run_beta_model` only to append random terms. Inputs were the published model inputs: the human `sample_results.tsv.gz` (relabel run 2026-11-20) and the mouse `sample_results_meta.tsv`. We used glmmTMB 1.1.9 and emmeans 1.11.2.8.

Fits: H0 reproduced the published human model; H1 recoded `region_match` as "exact area, plus PFC to dlPFC and temporal to MTG" (`region_recode_pairs.tsv`, column `pfc_as_dlpfc`, 32 of 99 study by reference pairs true); H2 added `(1 | study:query)` to H1; M0 reproduced the published mouse model; M1 added `(1 | study:query)` to it. `query` is the sample ID. Pilot fits on 10% of samples are in `fits/*_pilot10_pin500`.

`compare.py` writes `fixed_effects_<organism>.tsv`, `contrasts_<organism>.tsv` (Figure 2D covariate contrasts and Figure 2E within-reference method contrasts), `star_changes.tsv` and `tables.md`. Stars use the thresholds of `plot_combined_figures.R`. `contrasts_compare.py` compared H0 with H2 and M0 with M1 for every Figure 2 contrast (`contrasts_compare.tsv`) and rebuilt the human-minus-mouse scVI RF − Seurat F1 difference from saved tables with the delta method and a Wald SE² = SE_h² + SE_m² (`species_difference.tsv`). `fig2c_refit.R` redrew Figure 2C from H2 and M1 with the published effect-size rule and added the threshold (dropped by the published code) and the sample SD. `fig_sample_re_compare.py` drew the odds-ratio contrasts with stars from both fits (`fig_sample_re_compare.png`). `make_manifest.py` writes `manifest.json`.

## Results

H0 and M0 reproduced every published subclass table exactly. All fits converged with a positive-definite Hessian (`fits/*/fit_info.json`); the full H2 fit took 4.1 h.

With the recoded covariate (H1), matched-region samples scored 0.017 F1 higher (0.886 vs. 0.869; p < 1e-300; `fits/H1/files/region_match_emmeans_summary.tsv`), against -0.002 (p = 0.063) in the published fit. The SEA-AD DLPFC reference main effect changed sign (0.051 to -0.087 logit); Seurat's highest-scoring reference moved from SEA-AD DLPFC to the angular gyrus and SEA-AD MTG references. Adding the sample random effect (H2; SD 0.48, study SD 0.69) changed disease from *** to * (p = 0.024; difference still 0.007 F1) and male vs. female from *** to ns (p = 0.45), and changed three Figure 2E method contrasts. In mouse (M1; sample SD 0.49), treatment changed from *** to ns (p = 0.69). Tables: `tables.md`, `star_changes.tsv`.

The species difference was 0.055 (95% CI 0.028 to 0.082) from H0 and M0, as published, and 0.049 (0.019 to 0.079) from H2 and M1. The threshold effect was 0.33 (human) and 0.22 (mouse) logit (`fig2c_refit_values.tsv`).
