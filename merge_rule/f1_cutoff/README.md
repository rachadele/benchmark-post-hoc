# F1-cutoff merge rule

## Methods

`f1_cutoff_merge.py` used cached per-sample counts (whole cortex reference, scVI RF, 500 cells per type, cutoff 0). For cutoff c (0.6 to 0.8), we merged the lowest-F1 label below c with the same-family label its author cells were most often called (share per sample, then study, then across studies). We recomputed F1, precision and recall for the merged label (`merge_rule.f1_table`) and repeated until no label fell below c or none had a same-family partner. Precision was left out in samples with no predictions of the label. Types without author cells were untestable (`untestable.tsv`). CL terms came from the rename tables and OLS hierarchicalAncestors (`ols_cache.json`).

## Results

Starting F1 matched `family_groups/family_members.tsv`. Human merges ran from Pericyte + VLMC at 0.6 to four groups at 0.8. Mouse merged Macrophage + Microglia and Endothelial + Pericyte at every cutoff, and CA1-ProS + CA3 from 0.7. Microglia (human), Cajal-Retzius, neural stem cell and OPC (mouse) had no partner (`f1_cutoff_steps.tsv`, `f1_cutoff_summary.tsv`).
