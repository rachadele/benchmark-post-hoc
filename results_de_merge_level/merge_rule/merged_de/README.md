# Merged-type DE for the candidate pairs

## Aim
We tested whether a merged pair's DE agrees better with published PsychENCODE DE than its separate types do.

## Methods
`merged_de.py` summed the members' v2.2.0 per-donor pseudobulks (counts, expressing cells, kept cells, library sizes) and fitted one pooled 10-cohort model per merged type with the unchanged `psychENCODE-reanalysis/bin/limma_voom_analysis.R` (env r4.3, settings of `results_v2.2.0_limma_10cohort_2026-12`). It did the same for author-label pseudobulks (secondary table `merged_de_agreement.tsv`, mean Spearman of t over eight contrasts). `published_agreement.py` compared each pooled DE with the published tables (Emani et al.; schizophrenia, bipolar, autism, aging) as Figure S10 does (Spearman of lfc/lfcSE). The merged reference was an equal-weight Stouffer combination, Σz/√k over all k author types of the members (derived). `check_vascular5.py` checked the method.

## Results
The subclassvasc vascular label also holds Erythroid cells. The five-type sum matched its t exactly (ρ 1.00, eight contrasts, `method_check_vascular5.json`); the four-type sum gave ρ 0.95 to 1.00 (`method_check_vascular.tsv`). Our separate-type values reproduced Figure S10 (72 rows, `published_check_vs_s10.json`). Published tables lack PC, SMC, VLMC, L5 ET, PAX6, Erythroid, Myeloid and T Cell, so no vascular pair had a merged value. For eight pairs with both members, merged minus better member ranged from −0.05 to +0.11 (`published_agreement.tsv`).

## Files
`data/t/*.tsv.gz` (pooled t per merged type), `MANIFEST.sha256`. Pooled fits took 41 × ~2.5 min on 8 workers (16 min).
