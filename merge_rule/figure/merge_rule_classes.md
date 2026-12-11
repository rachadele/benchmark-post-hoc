# merge_rule_classes.png

![](merge_rule_classes.png)

**What it is.** One row per cell type, grouped by its class in the pipeline rename table (class_cell_type; name and verdict in the sidebar). Panel A shows the proportion of each type's author cells that the deployed classifier (whole cortex reference, scVI RF, 500 cells per type, cutoff 0) called any other member of its class, per sample, then per study (grey dots), then across studies (coloured dot). Panel B shows each type's own F1 (coloured dot) and the F1 of one merged label for the whole class (black bar), per sample, then per study, then across studies.

**How to read it.** The dashed line is the noise floor (human 4.7%, mouse 9.6%). A filled dot is a type confused with the rest of its class above the floor in two or more studies; an open dot is not. A class merge was supported only when every member was filled and no member's F1 decreased with the merged label (mean paired change below 0 or 95% interval below 0; studies, then samples, resampled 2000 times).

**What it shows.** No class met the rule as a whole.
- Human deep layer: not supported. L5 ET is identified cleanly (F1 0.87, 0% confusion with the others; above the floor in 0 of 4 studies); L5/6 NP is identified cleanly (F1 0.96, 1% confusion with the others; above the floor in 0 of 3 studies); L6 CT is identified cleanly (F1 0.87, 12% confusion with the others; above the floor in 1 of 3 studies).
- Human vascular: not supported. VLMC has author cells in only 1 study (F1 0.92, 0% confusion), so it cannot be shown to be noisy (Erythroid had no author cells and was not tested).
- Mouse vascular: not supported. Endothelial is identified cleanly (F1 0.98, 0% confusion with the others; above the floor in 0 of 6 studies); Endothelial F1 decreases when merged (0.98 to 0.97, interval -0.06 to +0.01); Pericyte has author cells in only 1 study (F1 0.50, 33% confusion), so it cannot be shown to be noisy (VLMC and SMC had no author cells and were not tested).
- Mouse hippocampal: not supported. DG has author cells in only 1 study (F1 0.93, 2% confusion), so it cannot be shown to be noisy; DG F1 decreases when merged (0.93 to 0.92, interval -0.03 to +0.01); CA3 has author cells in only 1 study (F1 0.70, 0% confusion), so it cannot be shown to be noisy; CA1-ProS has author cells in only 1 study (F1 0.68, 27% confusion), so it cannot be shown to be noisy (SUB-ProS and CA2-IG-FC had no author cells and were not tested).

Source: `benchmark-post-hoc/merge_rule/class_groups/class_groups.py`; values in `class_members.tsv`, `class_verdicts.tsv`, `subgroups.tsv` in that folder.
