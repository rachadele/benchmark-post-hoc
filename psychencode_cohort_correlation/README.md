# PsychENCODE cohort correlation

## Aim

We tested whether the eight PsychENCODE cohorts that Emani et al. (2024) reprocessed and annotated (CMC, DevBrain, MultiomeBrain, PTSDBrainomics, SZBDMulti-Seq, UCLA-ASD, Velmeshev-2019.1, Velmeshev-2019.2) scored more alike in the human benchmark than the other eight human query studies, to decide whether to keep only one of them in the models.

## Methods

`psychencode_correlation.py` read sample-level F1 from `/space/grp/rschwartz/rschwartz/evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier/100/dataset_id/SCT/gap_false/params_added/ref_*_cutoff_0_f1_results.tsv.gz` (cutoff 0, subclass level, labels with support > 0). For each method we averaged F1 per label over references and subsample sizes, then over samples per study, and computed the Spearman correlation of per-label F1 between every pair of studies sharing at least five labels. We compared the median within-PsychENCODE correlation with the median PsychENCODE-other correlation by permuting group labels (2,000 permutations, seed 0). Input hashes are in `manifest.json`.

## Results

PsychENCODE pairs correlated more strongly than mixed pairs with every method (median difference 0.16 for scVI random forest, 0.25 for kNN and 0.29 for Seurat; permutation p = 0.028, 0.030 and 0.004; `pairwise_spearman.tsv`). All eight cohorts share one set of 21 subclasses (20 for Velmeshev), and Mathys-2023 correlated with them as closely as they did with each other in a label-matched check, so shared label sets likely explain much of the effect.

<img src="psychencode_correlation.png" width="100%">

Figure 1. Spearman correlation of per-label F1 between human query studies for each method (top; black box, PsychENCODE cohorts; grey, fewer than five shared labels) and the distribution of pair correlations by group (bottom).

## Setting deviation profiles

To remove the shared-label confound, `psychencode_setting_profiles.py` used per-sample subclass macro F1 instead of per-label F1. For each study we took the mean per-sample macro F1 under each of 792 settings (method, reference, subsample size and cutoff), subtracted each setting's mean across the 16 studies, and correlated the resulting deviation profiles between studies (Spearman, settings shared by both studies, permutation test as above; `setting_profile_spearman.tsv`, `manifest_setting_profiles.json`).

PsychENCODE pairs had correlated deviations (median r 0.30) whereas mixed pairs (-0.21) and pairs of other studies (-0.06) did not (median difference 0.52, permutation p = 0.002). Because half of the studies are PsychENCODE cohorts, the per-setting mean leans toward them, which pushes mixed pairs negative; the within-PsychENCODE correlation does not depend on this. Mathys-2023 again tracked several PsychENCODE cohorts (r up to about 0.6 with SZBDMulti-Seq and CMC).

<img src="psychencode_setting_profiles.png" width="100%">

Figure 2. Spearman correlation of setting deviation profiles between human query studies (left; black box, PsychENCODE cohorts) and the distribution of pair correlations by group (right).

## Conclusion

The cohorts scored more alike than other studies both in per-label F1 and in how they responded to benchmark settings, consistent with one shared annotation source. We decided to keep one cohort (CMC) in the human models.
