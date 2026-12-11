# merge_rule_classes.png

![](merge_rule_classes.png)

**What it is.** One row per cell type with author cells, grouped by its class in the pipeline rename table (class_cell_type, named beside the sidebar), showing in panel A the proportion of the type's author cells that the deployed classifier (whole cortex reference, scVI RF, 500 cells per type, cutoff 0) called another member of its class (grey dots per study, coloured dot across studies) and in panel B the type's own F1 (coloured dot) and the F1 of one merged label for the class (black bar), each computed per sample, then per study, then across studies.

**How to read it.** The dashed line is the noise floor (human 4.7%, mouse 9.6%), a filled dot marks a type whose per-study confusion lies above the floor in two or more studies and an open dot one that does not, and the numbers in panel B are the own F1 (plain text) and the merged F1 (bold, once per class).

**What it shows.** Across studies, the proportion called another class member and own F1 were: human deep layer, L5/6 NP 1% (F1 0.96; above the floor in 0 of 3 studies), L5 ET 0% (F1 0.87; above the floor in 0 of 4 studies), L6 CT 12% (F1 0.87; above the floor in 1 of 3 studies), L6b 20% (F1 0.70; above the floor in 3 of 5 studies), merged F1 0.89; human vascular, VLMC 0% (F1 0.92; above the floor in 0 of 1 studies), Endothelial 18% (F1 0.66; above the floor in 3 of 7 studies), SMC 23% (F1 0.61; above the floor in 2 of 2 studies), Pericyte 55% (F1 0.47; above the floor in 2 of 2 studies), merged F1 0.82; mouse vascular, Endothelial 0% (F1 0.98; above the floor in 0 of 6 studies), Pericyte 33% (F1 0.50; above the floor in 1 of 1 studies), merged F1 0.97; mouse hippocampal, DG 2% (F1 0.93; above the floor in 0 of 1 studies), CA3 0% (F1 0.69; above the floor in 0 of 1 studies), CA1-ProS 27% (F1 0.68; above the floor in 1 of 1 studies), merged F1 0.92.

Source: `benchmark-post-hoc/merge_rule/class_groups/class_groups.py`; values in `class_members.tsv` in that folder.
