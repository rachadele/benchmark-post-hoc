# Condition effects on F1 across classifiers and configurations

## Aim

We tested whether the conclusion of Supplementary Note 9 (no significant condition differences at the deployed setting) held for the other classifiers and configurations.

## Methods

We repeated the tests of `../condition_effects_per_study` on the same per-sample subclass F1 tables and condition definitions (`manifest.json`). Groups with at least three samples were compared within each study with a Wilcoxon rank-sum test. P-values were adjusted by the Benjamini-Hochberg method within each configuration, separately for study-level and cell-type tests. Human and mouse tests shared a family for the aggregated reference and for the per-sample means, as in Figure S8. We also adjusted over all configurations together (`p_adj_all_configs`).

Analysis (a) covered three classifiers with the aggregated reference, 500 cells per type and cutoff 0. Analysis (b) covered 792 human and 216 additional mouse-only configurations (classifier, reference, size, cutoff). Configurations share samples, so counts of configurations are not independent evidence. For the figure we averaged each sample's F1 over all configurations of its species, then repeated the study tests on those means (`config_mean_tables.py`). `./run.sh CACHE_DIR` regenerates all outputs.

## Results

In (a), F1 in the CMC cohort was 0.07 lower in schizophrenia with scVI kNN (adjusted p = 0.002). The difference was 0.05 with scVI RF (adjusted p = 0.11) and 0.04 with Seurat (adjusted p = 0.37). No other study differed. One cell type did: with Seurat, microglia F1 in Mathys-2023 was 0.13 lower in cases (adjusted p = 0.03) (`a_*`).

In (b), CMC differed significantly in 297 of 792 human configurations, always lower in cases (`report_numbers.json`). The other studies gave ten significant tests, and cell-type tests were significant in 16 configurations (`b_numbers.json`). Adjusted over all configurations, only CMC with scVI kNN, the aggregated reference and 50 cells per type remained (six cutoffs), and no cell type did.

On the per-sample means over all configurations, F1 in CMC was 0.05 lower in schizophrenia (adjusted p = 0.014). No other study differed (adjusted p ≥ 0.96; `c_study_tests.tsv`).

## Conclusion

The Note 9 statement holds at the deployed setting but does not extend to all classifiers. F1 was lower in CMC cases in 788 of 792 configurations.

## Figure

`condition_effects_all_configs.png`: Figure S8 layout, values averaged over 792 human and 288 mouse configurations (`caption_numbers.json`).

(A) Per-sample subclass macro F1 by condition within each study (dots are samples; brackets give the adjusted Wilcoxon result and the number of configurations significant on their own out of those tested) differed only in CMC (297 of 792).

(B) Control minus condition mean F1 for each cell type in human studies (red, lower F1 in the condition; grey, absent or under three samples per group) was shifted furthest from zero in CMC (median 0.04).

(C) The same in mouse studies (black dots mark contrasts too small to test) gave larger differences, mostly from groups with fewer than three samples.

Cell types absent from some references were averaged over fewer configurations (`c_celltype_means.tsv`).
