# fig_noise_floor.png

![](fig_noise_floor.png)

**What it is.** Panel A shows confusion (the larger of A to B and B to A; per sample, then per study, then across studies) for the 247 clearly distinct pairs that form the noise floor (bottom row) and for the sibling candidate pairs (labelled rows, 95% bootstrap intervals over samples within study); panel B shows each candidate's deployed F1 for the two types separately (open circles) and merged (bar).

**How to read it.** The dashed line marks the threshold X = 4.8%, the 99th percentile of the noise floor, and the shaded band marks its bootstrap 95% interval. Colour classes each candidate interval as above X, below X or spanning X. Circles pass the rule (two or more studies reach X) and diamonds fail it. The x axis is linear below 1% and logarithmic above it; the noise box collapses at 0 because most noise pairs had no confusion.

**What it shows.** Five sibling groups were clearly above the noise in at least two studies (Pericyte–VLMC, L2/3-6 IT–L5 ET, L6 CT–L6b, SNCG–PAX6 with LAMP5, PVALB–Chandelier). Endothelial–VLMC was above the noise in one study only, and Microglia–T cell was below it.

Source: `noise_floor.py`; data `candidates.tsv`, `pairs_all.tsv`, `threshold.tsv`.
