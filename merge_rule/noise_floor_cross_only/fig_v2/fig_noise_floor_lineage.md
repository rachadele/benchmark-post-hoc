# fig_noise_floor_lineage.png

![](fig_noise_floor_lineage.png)

**What it is.** Panel A shows, for each sibling candidate pair (rows, coloured by lineage), the confusion s (the larger of A to B and B to A, averaged per sample, then per study, then across studies) with its 95% bootstrap interval over samples within study, above the 240 cross-lineage assumed-distinct pairs (grey, bottom row), and panel B shows deployed F1 for the two types separately (open circles) and merged (bar).

**How to read it.** A pair sits outside the noise where its interval lies right of the dashed p99 line (4.9%), the dotted line marks p95 (0.1%), the thin dashed line marks p99 without the three numbered outliers (1.9%), circles pass the rule (s above p99 in two or more studies) and diamonds fail it, the x axis is linear below 1% and logarithmic above, and a black merged bar means merging gained at least 0.02 F1 over the better single type.

**What it shows.** Six sibling pairs passed the rule, the p99 floor fell from 4.9% to 1.9% without three one-study outliers: 1, Oligo–SMC: 1 of 42 SMC cells called Oligodendrocyte, 1 sample, all in CMC (s = 16.7%); 2, Oligo–Endo: 23 of 668 Endothelial cells called Oligodendrocyte, 10 samples, all in GSE180928.1 (s = 12.0%); 3, PVALB–Micro: 2 of 2,886 PVALB cells called Microglia, 2 samples, all in GSE180928.1 (s = 6.2%).

Source: `fig_noise_floor_lineage.py`; data `candidates.tsv`, `pairs_all.tsv`, `percentiles.tsv`, `top10_assumed_distinct.tsv` (copied from `../`). Colours: `benchmark-post-hoc/manuscript_palette.tsv` (excitatory = Glutamatergic, inhibitory = GABAergic, vascular = Vascular, glia/immune = Non-neuronal).
