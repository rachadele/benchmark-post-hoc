# merge_rule_classes.png

![](merge_rule_classes.png)

**What it is.** One row per cell type with author cells, grouped by its class in the pipeline rename table (class_cell_type, named beside the sidebar), showing in panel A the proportion of the type's author cells that the deployed classifier (whole cortex reference, scVI RF, 500 cells per type, cutoff 0) called another member of its class (grey dots per study, coloured dot the mean across studies) and in panel B the type's own F1 (coloured dot) and the F1 of one merged label for the class (black bar), each computed per sample, then per study, then across studies.

**How to read it.** The dashed line is the noise floor (human 4.7%, mouse 9.6%), the numbers in panel B are the own F1 (plain text) and the merged F1 (bold, once per class), and the Studies and Cells columns give the number of studies with author cells of the type and their total author cells under the whole cortex reference.

**What it shows.** Across studies, the proportion called another class member and own F1 were: human deep layer, L5/6 NP 1% (F1 0.96), L5 ET 0% (F1 0.87), L6 CT 12% (F1 0.87), L6b 20% (F1 0.70), merged F1 0.89; human vascular, VLMC 0% (F1 0.92), Endothelial 18% (F1 0.66), SMC 23% (F1 0.61), Pericyte 55% (F1 0.47), merged F1 0.82; mouse vascular, Endothelial 0% (F1 0.98), Pericyte 33% (F1 0.50), merged F1 0.97; mouse hippocampal, DG 2% (F1 0.93), CA3 0% (F1 0.69), CA1-ProS 27% (F1 0.68), merged F1 0.92.

Source: `benchmark-post-hoc/merge_rule/class_groups/class_groups.py`; values in `class_members.tsv` in that folder.
