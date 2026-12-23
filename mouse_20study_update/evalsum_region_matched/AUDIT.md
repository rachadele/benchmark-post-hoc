# Audit of evaluation_summary.nf for region-split mouse references

Branch region-matched-references (3c0c1ea0 plus one uncommitted edit). No code was changed.

## Tests

We ran the aggregation, join, config ranking and GLMM scripts on ref_50, cutoff 0 (/space/grp/rschwartz/rschwartz/benchmark-tracking/unattended/runs/evalsum_region_audit_20261219T1450/test). No split-reference row of the other region survived (0 of 17,544 sample rows, 0 of 99,120 label rows); the rule removed 7,731 rows. Samples split 148 cortex, 58 hippocampus and 5 unassignable. GSE199460.2 kept no split rows. The four GSE267545.1 samples followed the override. Per region, baseline and deployed rows covered the same samples.

## Verdicts

| File / step | Verdict |
|---|---|
| workflows/evaluation_summary.nf:120 | needs change (D1) |
| aggregate_results.py | needs change (D2, D3, D9) |
| add_params.py, join_metadata.py, colors, human region_match | OK |
| model_performance_aggregated.R:57 | needs change (D4) |
| plot_config_ranking.py:60 | needs change (D5) |
| celltype_metrics_summary.py:81, study_variance.py:179, plot_cutoff.py | needs change (D6) |
| model_assay_effects.R:59 | needs change (D7) |
| plot_combined_figures.R | needs change (D8) |
| standalone heatmap, unknown fraction, pull tables | needs change (D6) |
| standalone "whole cortex" scripts | OK |
| make_supplement_tables.py | unknown |

## Defects and fixes

D1. annotation-benchmark score (4918778 and HEAD 60df24c) writes no sample_region_assignment.tsv. `ifEmpty([])` therefore turns the rule off without a warning. The stopped run used hand-copied files. Fix: add a required `region_assignment` parameter and fail when references end in `_region_*` and the parameter is unset.

D2. Line 277: samples missing from the table silently become "unassignable". Fix: raise an error.

D3. Lines 284-285: MOp rows for hippocampal samples (696 sample rows) and all unsplit rows of GSE199460.2 survive as "other". They reach all steps except the GLMM. Fix: keep only deployed and baseline rows of assigned samples at aggregation.

D4. The GLMM filter is uncommitted. MOp contains only cortex samples. The raw gain of matched over unmatched whole cortex was 0.03 (cortex) vs. 0.09 (hippocampus). Fix: commit the filter, keep unsplit Yao excluded, and add `sample_region` plus `reference:sample_region`, with emmeans by region.

D5. Configs use the raw reference, so `dropna()` kept 1 of 20 studies. Fix: use `deployed_reference`.

D6. These steps average over or group by raw references of every role. Fix: filter by role and group by `deployed_reference`.

D7. No role filter. Also, 13 of 20 studies lack suspension type in assets/study_metadata_mus_musculus.tsv (predates the branch).

D8. Panel D has no abbreviations for "region matched". Raw boxplots join on the raw reference and miss matched levels. Mouse subsample_ref is fixed at 500, while the run used 100.

D9. For mouse, region_match is always False, and study_factor_summary reports the uncorrected query_region.
