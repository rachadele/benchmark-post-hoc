# Bootstrap rank summaries

## Aim

The study-weighted ranking (sc-manuscript Supplementary Note 6) called a configuration indistinguishable from the top one when the 95% interval of their paired difference included 0. Because the top configuration was chosen from the same data, this test favours it. We summarized instead how often each configuration ranked first and how far its rank varied.

## Methods

`bootstrap_rank_summaries.py` recomputed per-sample subclass macro F1 at threshold 0 with 500 reference cells per type, with and without the coverage penalty, using the definitions in `reference_coverage/reference_coverage.py`. Inputs were the pre-relabel human results (homo_sapiens_three_classifier_cmc_only, nine studies) and mus_musculus_split_taxonomy (seven studies). The 2,000 study resamples came from NumPy `default_rng(42)` as in `plot_config_ranking.py`; the script reproduced both `ranking.tsv` files (`manifest.json`). Within each resample, configurations, classifiers (best reference per classifier) and references (mean over classifiers) were ranked. Tied units received the average rank and split the first-place credit; no ties occurred (`n_resamples_tied_first`). Per study, we also ranked configurations and computed the Spearman correlation of these rankings for every pair of studies (all configurations shared).

## Results

Without the penalty, scVI + RF with SEA-AD DLPFC ranked first in 38% of resamples, Seurat with ACC in 28%, scVI + kNN with SEA-AD MTG in 21% and scVI + RF with ACC in 11%; the 95% rank interval of each spanned first to at least 13th (`config_rank_summary.tsv`). SEA-AD DLPFC was the top reference in 57% of resamples (`reference_rank_summary.tsv`). The penalty changed these proportions by less than 0.02. In mouse, Seurat with the 10x isocortex and hippocampus reference ranked first in every resample without the penalty, and Seurat with the aggregated reference ranked first in 98% with it.

The top two configurations differed by less than 0.001 in human (both schemes) and by 0.04 (no penalty) and 0.06 (penalty) in mouse (`per_species_study_consistency.tsv`). Without the penalty, Seurat with the 10x reference ranked first in five of seven mouse studies tied for first with four others (F1 = 1.00) in GSE199460.2 and ranked second in GSE181021.2 (`per_study_top_configs.tsv`). scVI + RF with SEA-AD DLPFC ranked first in five of nine human studies and 19th in GSE144136 and GSE180928.1. The mean pairwise Spearman correlation was 0.57 in human (range 0.15 to 0.86) and 0.55 in mouse (0.24 to 0.98), and 0.49 and 0.47 with the penalty.

Under the penalty, the aggregated mouse reference was the best reference for all three classifiers (in 98% to 100% of resamples; `classifier_best_reference.tsv`). Author types missing from at least one reference covered 0.7% of human query cells (study-weighted; 1.3% pooled) and 18% of mouse cells (15% pooled) (`missing_type_coverage.tsv`). Each human reference except HMCAS lacked at most 0.2%; the mouse 10x and Smart-seq references lacked 8% (pooled 11%, the value in Note 6).
