# fig_noise_floor_v4.png

![](fig_noise_floor_v4.png)

**What it is.** Panel A shows the confusion between the two types of each sibling candidate pair (larger of the two directions, averaged per sample, then per study, then across studies; line: 95% bootstrap interval; colour: lineage) above the 240 cross-lineage pairs that should be distinct (grey), and panel B shows deployed F1 for each type separately (dots coloured by cell type) and if merged (black bar).

**How to read it.** The dashed line is the noise floor (4.9%), the 99th percentile of confusion between pairs that should be distinct, set by three pairs each seen in a single study (Oligo–SMC, Oligo–Endo, PVALB–Micro; 1.9% without them, p95 0.1%); circles are pairs above the floor in two or more studies, diamonds in fewer, the x axis of A is linear below 1% and logarithmic above, and the shaded bold row is the one merge applied.

**What it shows.** Six pairs were above the noise floor in two or more studies, and only PC + VLMC was merged (2 studies above the floor, F1 0.924 to 0.979, +0.054); the others stayed split because merging lowered F1 for IT + L5 ET (-0.002), L6 CT + L6b (-0.042), SNCG + PAX6 (-0.055), PVALB + Chand (-0.147), while LAMP5 + SNCG (+0.022) gained F1 but is a known biological distinction.

Source: `fig_noise_floor_v4.py`; data `../fig_v2/candidates.tsv`, `pairs_all.tsv`, `percentiles.tsv`, `top10_assumed_distinct.tsv`. Colours: `benchmark-post-hoc/manuscript_palette.tsv` (lineage: global/family level; cell type: class level where the type has an entry; L5 ET, L6 CT, L6b, L5/6 NP, Pericyte, VLMC, SMC, Endothelial, T Cell use fallback colours listed in the script).
