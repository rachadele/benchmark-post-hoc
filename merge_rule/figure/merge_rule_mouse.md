# merge_rule_mouse.png

![](merge_rule_mouse.png)

**What it is.** Panel A shows, for each pair of mouse subclasses in the same pipeline family with author cells in at least two studies, the confusion between the two types under the deployed aggregated (whole cortex) reference (larger direction, averaged per sample, then per study, then across studies; line: 95% bootstrap interval; colour: family, also shown as the sidebar left of the labels, where rows of one family form a block named beside it; inside each block, rows run from the lowest to the highest deployed F1 of the weaker type, ties broken by the F1 if merged) above the 154 cross-family pairs that should be distinct (grey), and panel B shows deployed F1 for each type (dots coloured by cell type) and if merged (black bar).

**How to read it.** The dashed line is the noise floor (9.6%), the 99th percentile of confusion between pairs that should be distinct (7.2% without pairs confused in one study only; p95 0.7%), set mostly by Oligo–OPC (20%) and OPC–NSC (11%); the x axis of A is linear below 1% and logarithmic above; a grey band and bold label mark the rows the rule merges (above the floor in two or more studies, no member's F1 lower if merged): Micro – Macro.

**What it shows.** One pair met the merge rule: Micro + Macro (F1 gain +0.311); neuronal pairs (IT layers, Lamp5, Sst, Pvalb), PC–VLMC and SMC–VLMC could not be tested because no mouse study gives author labels for them in two or more studies, and Endo–VLMC and Endo–SMC depend on the Endo direction only.

Source: `merge_rule_mouse.py`; data in `../../merge_rule_mouse`: `candidates.tsv`, `pairs_all.tsv`, `percentiles.tsv`, `top10_assumed_distinct.tsv`, `threshold.tsv` (row values in `f1_by_pair_ordered.tsv`); per-pair support (not drawn): `merge_rule_mouse_support.tsv` (from `counts_mouse_scvi_rf_500.tsv.gz`, reference whole_cortex). Colours: `benchmark-post-hoc/manuscript_palette.tsv`; Endothelial, Pericyte use the fig_v4 fallback colours.
