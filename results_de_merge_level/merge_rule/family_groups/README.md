# Whole-family merge test

## Methods
`family_groups.py` (copied from `../class_groups/class_groups.py`) grouped types by family_cell_type of the pipeline rename tables and used the cached deployed counts (whole cortex, scVI RF, 500 cells per type, cutoff 0). Per member we computed own F1, the share of its author cells called another family member, the family-merged F1 and the paired change (merged minus own) with a bootstrap interval over studies, then samples. All values were averaged per sample, then study, then across studies. Own F1 matched `../class_groups/class_members.tsv` within 5e-5 (13 types).

## Results
Merged F1 (`family_summary.tsv`): human glutamatergic 0.99, GABAergic 0.94, vascular 0.82; mouse glutamatergic 0.55, vascular 0.97, CNS macrophage 0.99. Per-member values are in `family_members.tsv`. Figure: `../figure/merge_rule_families.png`.

## Families not tested
Single-type families: astrocyte, oligodendrocyte, OPC, microglia (human); astrocyte, oligodendrocyte, OPC, neural stem cell (mouse). Human immune had author cells for T Cell only. Mouse GABAergic had no subclass-level author cells. Members without author cells: human Erythroid; mouse L2/3-6 IT, CT, NP, L5 ET, L6b, SUB-ProS, CA2-IG-FC, VLMC, SMC. Mouse author cells labelled only at family level (Cortical glutamatergic 1,136; GABAergic 163; Vascular 445) were not members.
