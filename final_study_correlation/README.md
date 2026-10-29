# Correlation among the final human query studies

## Aim

After keeping one PsychENCODE cohort (CMC), we checked how similar the benchmark results of the nine remaining human query studies were, using the two measures from `../psychencode_cohort_correlation`.

## Methods

`final_study_correlation.py` read `/space/grp/rschwartz/rschwartz/evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier_cmc_only/100/dataset_id/SCT/gap_false/params_added/` (subclass level). We correlated per-label F1 at cutoff 0 between studies for each method (at least five shared labels), and correlated setting deviation profiles (mean per-sample macro F1 under each of 792 settings minus that setting's mean across the nine studies; at least 50 shared settings). Pair values are in `final_study_spearman.tsv`; input hashes in `manifest.json`.

## Results

Median pairwise Spearman r was 0.45 (scVI random forest), 0.32 (kNN) and 0.41 (Seurat) for per-label F1, and -0.11 for setting deviation profiles. The highest per-label correlations fell among studies with few author labels (GSE157827, GSE174332, GSE180928.1, GSE211870, GSE237718), where correlations rest on five to 12 labels. In setting profiles, CMC and Mathys-2023 correlated most (r = 0.79), followed by GSE211870 and GSE237718 (0.68).

<img src="final_study_correlation.png" width="100%">

Figure 1. Spearman correlation between the nine final human query studies of per-label F1 for each method (first three panels) and of setting deviation profiles (right); grey, too few shared labels.
