# DE reproducibility across PsychENCODE cohorts

## Aim
We tested which pipeline subclass types give reproducible DE across PsychENCODE cohorts, and whether merging a candidate pair from the merge-rule figure makes DE more reproducible.

## Methods
No per-cohort DE existed (both 10-cohort runs fit one model over all donors), so `per_cohort_limma.R` fitted limma-voom per cohort from the existing v2.2.0 pseudobulks, following `psychENCODE-reanalysis/bin/limma_voom_analysis.R`. Donors needed ten or more cells of the type and cohorts ten or more such donors. Merged types summed member pseudobulks. Reproducibility (`summarize_reproducibility.py`) was the Spearman ρ of moderated t between two cohorts, averaged over cohort pairs per contrast, then over age, sex and disorder contrasts. The two Velmeshev cohorts were not paired. Intervals were leave-one-cohort-out. Merges were compared with their members on matched cohort pairs.

## Results
Reproducibility was low for every type (ρ −0.04 to 0.09, `reproducibility_by_type.tsv`). It was highest for SST, SNCG and Chand, and lowest for Micro, macrophages and Oligo. Merging a pair changed ρ by −0.04 to +0.03 relative to the better member (`merge_vs_members.tsv`); the four-way vascular merge gave +0.18, but on five cohort pairs only; PC + VLMC gave 0.09 vs. 0.08 for PC, within the leave-one-cohort-out range. Summed four-way vascular t matched the subclassvasc run (median ρ 0.99, `manifest.json`).

## Conclusion
Genome-wide per-cohort DE barely replicated, so this measure cannot separate merge candidates.
