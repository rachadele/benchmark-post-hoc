# Supplementary Note 6 on the relabel rescore

We reran the Note 6 analyses (human only; subclass, threshold 0, 500 reference cells per type, seed 42, 2,000 study resamples) on homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20 with `../bootstrap_rank_summaries.py --human_summary` and `run_destinations_relabel.py`. The baseline ranking matched evaluation_summary.nf/bin/plot_config_ranking.py run on the new sample_results. Line numbers refer to sc-manuscript/supplement.md (main, up to date on 2026-11-24).

## Line 98

Sample counts (427, 191, 68%, 911) did not change. "No human configuration ranked clearly highest" still holds: the top configuration ranked first in 38% of resamples before and in 56% after (`config_rank_summary.tsv`). "Best configurations of the three classifiers scored within 0.01" still holds. Before, all three scored 0.86; after, they scored 0.898 (scVI RF), 0.897 (Seurat) and 0.896 (kNN). "16 of 33 configurations were indistinguishable" changed to 15 of 33 (`manifest.json`, reproduction_checks). The top-two gap was 0.0001 before and 0.002 after (`per_species_study_consistency.tsv`).

## Line 100

The best reference for scVI RF was still SEA-AD DLPFC (P = 0.57 before, 0.86 after), and for Seurat it was still ACC (0.73 before, 0.66 after). For kNN, SEA-AD MTG changed to S1 (DPSCS): P(SEA-AD MTG) decreased from 0.70 to 0.06, and P(S1) increased from 0.30 to 0.94 (`classifier_best_reference.tsv`). The claim "DFC scored lowest with every classifier" still holds. "The penalty did not change the highest or lowest human references" also still holds. Mouse is unaffected.

## Line 102 and Figure S5B

Missing-type cells and their destinations were identical. The comparison covered 409 of 409 rows (`destinations.tsv` vs. absent_type_destinations/ref500), so 97%, 76%, 77% and "eight human references" still hold. Missing types covered 0.7% of human cells, as before (`missing_type_coverage.tsv`).

## Figure S5A and caption (line 107)

Every human reference-classifier F1 increased by 0.027 to 0.044, so panel A needs to be redrawn. The caption still holds, but the reference order by mean coverage-penalty score changed. The old order began SEA-AD DLPFC, ACC, SEA-AD MTG, AnG, S1. The new order begins SEA-AD DLPFC, AnG, S1, ACC, SEA-AD MTG, and positions 6 to 11 did not change.

## Methods, lines 224 to 230

No data values; settings unchanged. The line 228 criterion now yields 15 configurations.

## Other

The mean pairwise Spearman correlation of per-study rankings was 0.57 before and 0.59 after. GSE144136's winner changed from kNN with SEA-AD MTG (0.68) to scVI RF with HMCAS (0.84).
