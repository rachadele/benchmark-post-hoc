# fig_noise_floor_v3.png

![](fig_noise_floor_v3.png)

**What it is.** Panel A shows the confusion s (larger of A to B and B to A, averaged per sample, then per study, then across studies) with its 95% bootstrap interval for each sibling candidate pair, coloured by lineage, above the 240 cross-lineage assumed-distinct pairs (grey), and panel B shows deployed F1 for each type separately (dots coloured by cell type) and merged (black bar).

**How to read it.** A pair passes the rule (circle; diamonds fail) when s exceeds the dashed p99 floor (4.9%) in two or more studies, the dotted line marks p95 (0.1%), the thin dashed line marks p99 without the three numbered outliers (1.9%), the x axis of A is linear below 1% and logarithmic above, and the shaded bold row is the one merge applied.

**What it shows.** Six pairs passed the rule, and only PC + VLMC was merged (2 studies above p99, F1 0.924 to 0.979, +0.054); the other passing pairs stayed split because merging lowered F1 for IT + L5 ET (-0.002), L6 CT + L6b (-0.042), SNCG + PAX6 (-0.055), PVALB + Chand (-0.147), while LAMP5 + SNCG (+0.022) gained F1 but is a known biological distinction.

Source: `fig_noise_floor_v3.py`; data `../fig_v2/candidates.tsv`, `pairs_all.tsv`, `percentiles.tsv`, `top10_assumed_distinct.tsv`. Colours: `benchmark-post-hoc/manuscript_palette.tsv` (lineage: global/family level; cell type: class level where the type has an entry; L5 ET, L6 CT, L6b, L5/6 NP, Pericyte, VLMC, SMC, Endothelial, T Cell use fallback colours listed in the script).
