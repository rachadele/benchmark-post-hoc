# Per-cell-type pH and agonal signatures and the CMC case F1 gap

## Aim

All-cell, neuronal and glial signatures did not explain the lower macro F1 in CMC cases (`../cmc_case_f1_ph_genes`). Pooling can hide a signal in one type, so we repeated the analysis per author cell type.

## Methods

Pseudobulks, axis weights, gene filter, normalization, signature and OLS (HC3) models were those of `../cmc_case_f1_ph_genes/analyze.py`. Each author type was scored on its own pseudobulk. Pseudobulks under 100,000 counts were dropped. A type was kept if at least 20 cases and 20 controls remained among the 100 samples. Seventeen of 27 types passed; Chandelier, Pax6, L5 ET, microglia, Sst Chodl, PC, VLMC, Endo, Immune and SMC did not (`celltype_inclusion.tsv`, with counts per group and in the 88-sample set).

Per type and signature we tested case vs. control (Welch, Wilcoxon) and Spearman correlation with recorded pH and PMI. The signature (alone, and with PMI) was added to the four macro F1 models on the 88-sample set, limited to samples scored for that type. Per-type F1 targets were the labels among the five largest within-type contributions for any classifier; L6 CT, VIP, SST, L6b and L5/6 NP were testable, whereas microglia, PAX6 and Immune were not (`per_type_gap_targets.tsv`). Per-sample F1 for the label (`../cmc_case_f1/per_sample_celltype_metrics.tsv`) was modelled the same way. P-values were adjusted (Benjamini-Hochberg) across cell types within each signature, outcome, classifier and model. We ran 434 tests: 102 group and correlation tests, 272 macro F1 signature terms and 60 per-type F1 signature terms.

## Results

No per-type signature differed between groups after adjustment (smallest adjusted p = 0.68; `signature_tests_per_type.tsv`). No per-type pH signature tracked recorded pH (raw p ≥ 0.08), although the all-cell version did (ρ = -0.37). This suggests that the all-cell correlation reflects composition (Figure A).

Per-type signatures changed the macro F1 case coefficient little (median 0-1% removed; Figure B; `linear_models_per_type.tsv`). One term survived adjustment: the L4 IT pH signature predicted scVI kNN F1 (adjusted p = 0.03) and removed 7% of the gap (14% with PMI vs. 8% with PMI alone). For L6 CT, neither signature predicted macro F1 (p ≥ 0.06) and neither removed more of the gap than PMI.

For L6 CT F1 itself (46 samples), PMI removed 11-36% of the case coefficient and the pH signature 5-13% (p ≥ 0.08; `per_type_f1_gap_models.tsv`). Only the VIP pH signature predicted VIP F1 for scVI RF (adjusted p = 0.04).

## Conclusion

Per-type scoring did not reveal a pH or agonal signal that explains the lower F1 in cases. The two adjusted hits, among 434 tests, are exploratory.

## Figure

`cmc_case_f1_ph_genes_per_type.png`. (A) Spearman ρ between each per-type signature and recorded pH; dashed lines mark the all-cell values; * raw p < 0.05. (B) Percentage of the case macro F1 gap removed by adding the per-type signature (88-sample set, samples scored for the type); filled, pH; open, agonal.

## Files

`run.sh` regenerates all outputs and `manifest.json` (sha256, timestamps). `per_sample_signature_per_type.tsv` holds donor values and is git-ignored.
