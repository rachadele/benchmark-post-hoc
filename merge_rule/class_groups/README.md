# Whole-class merge test

## Aim
We tested whether whole pipeline classes (class_cell_type) could be merged into one label.

## Methods
`class_groups.py` used the cached deployed counts (whole cortex, scVI RF, 500 cells per type, cutoff 0). Per member, we computed the proportion of author cells called another class member, own F1 and merged F1 (per sample, study, then across studies). A member was noisy when that confusion was above the noise floor (human 4.7%, mouse 9.6%) in two or more studies. A class merge was supported only if every member was noisy and no member's F1 decreased when merged (paired bootstrap as in `../f1_gain_ci`). We also tested every sub-group of two or more members. Pair F1 matched `../f1_gain_ci/f1_gain_ci.tsv` within 5e-5.

## Results
No class and no sub-group met the rule (`class_verdicts.tsv`, `subgroups.tsv`).

| Class | Members | Verdict | Reason |
|---|---|---|---|
| Human deep layer | L5 ET, L5/6 NP, L6 CT, L6b | not supported | L5 ET (F1 0.87) and L5/6 NP (0.96) are identified cleanly; L6 CT is above the floor in one study |
| Human vascular | Endo, PC, SMC, VLMC | not supported | VLMC has author cells in one study, so it cannot be shown to be noisy |
| Mouse vascular | Endo, PC | not supported | Endo is identified cleanly (F1 0.98); PC has one study |
| Mouse hippocampal | CA1-ProS, CA3, DG | not supported | Every member has author cells in one study |

Human immune had author cells for T Cell only; mouse deep layer had none. Figure: `../figure/merge_rule_classes.png`.
