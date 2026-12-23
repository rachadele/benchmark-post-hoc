# Brain pH and the CMC case-vs-control F1 gap

## Aim

We investigated whether brain pH differed between CMC schizophrenia cases and controls, and whether adjusting for pH, alone or with post-mortem interval (PMI), reduced the lower per-sample subclass macro F1 in cases (`../cmc_case_f1`).

## Methods

pH and PMI were read from the donor metadata carried from Gemma into the prediction tables (`../cmc_case_f1/cells.parquet`). All pH values matched an independent Gemma download (`../../../psychENCODE-reanalysis/gemma/metadata/CMC_sample_meta.tsv`). Two pH values outside 5-8 (one control, one case) were treated as implausible. Results are given with them set to missing and with them kept. Outcomes were per-sample macro F1 for scVI RF, scVI kNN and Seurat at the deployed setting (aggregated reference, 500 cells per type, cutoff 0; `../cmc_case_f1/per_sample_metrics.tsv`) and the per-sample mean over all 792 configurations (`../condition_effects_all_configs/c_sample_mean_f1.tsv`). pH was compared between groups with Welch t and Wilcoxon rank-sum tests. Linear models matched `../cmc_case_f1/linear_models.tsv` (OLS, HC3 errors, F1 ~ case + covariates) and were fitted on the 88 samples with plausible pH and PMI. The script reproduced the nine prior unadjusted, pH and PMI coefficients.

## Results

pH was recorded for 91 of 100 samples (49 controls, 42 cases; `availability.tsv`). With the two implausible values removed, mean pH was 6.43 ± 0.34 in controls and 6.41 ± 0.33 in cases (difference -0.02, 95% CI -0.16 to 0.12; Welch p = 0.76; `ph_tests.tsv`). With them kept, the case SD was 5.5 and the difference was still not significant. pH did not correlate with PMI (Spearman ρ = 0.04). PMI was longer in cases (28 vs. 15 h).

Adjusting for pH did not change the gap (`linear_models_ph.tsv`). The case coefficient changed by 2% or less in either direction for every outcome. Adjusting for PMI reduced it by 9-22%. Adding pH to PMI changed this by at most two percentage points. With pH and PMI, the gap remained for RF (-0.047, CI -0.084 to -0.011), kNN (-0.070, CI -0.108 to -0.032) and the all-configuration mean (-0.048, CI -0.077 to -0.018). The Seurat interval included zero (-0.040, CI -0.087 to 0.006), as it did with PMI alone. Both implausible values came from samples without PMI, so the 88-sample models were identical with and without them. Models using every sample with pH (89 or 91) gave the same result.

## Conclusion

Brain pH did not differ between cases and controls in CMC and does not explain the lower F1 in cases. Of the two agonal measures available, only PMI accounts for part of the gap.

## Files

`analyze.py` (run by `run.sh`), `availability.tsv`, `ph_tests.tsv`, `linear_models_ph.tsv`, `report_numbers.json`, `manifest.json` (sha256 and timestamps). `per_sample_model_input.tsv` holds donor values and is excluded by `.gitignore`.
