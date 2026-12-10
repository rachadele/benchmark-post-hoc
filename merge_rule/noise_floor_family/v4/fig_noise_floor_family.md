# fig_noise_floor_family.png

![](fig_noise_floor_family.png)

**What it is.** Panel A shows the confusion between the two types of each candidate pair (types that share a family_cell_type in the pipeline rename table; larger of the two directions, averaged per sample, then per study, then across studies; line: 95% bootstrap interval over samples; colour: family, also shown as the sidebar left of the labels, where rows of one family form a block named beside it) above the 247 pairs of types from different families, which should be distinct (grey). Panel B shows deployed F1 for each type (dots coloured by cell type) and if merged (black bar). Deployed whole-cortex reference only.

**How to read it.** The dashed line is the noise floor (4.7%), the 99th percentile of confusion among pairs that should be distinct (1.9% without pairs whose confusion comes from one study; p95 0.60%). Black named dots are the floor pairs at or above the line (Oligo–SMC, Oligo–Endo, PVALB–Micro). Circles are pairs above the floor in two or more studies, diamonds in fewer. The x axis of A is linear below 1% and logarithmic above.

**What it shows.** Six candidate pairs were above the noise floor in two or more studies; pooling them would give 15 DE types (today 18): PC + VLMC; IT + L5 ET; L6 CT + L6b; LAMP5 + SNCG + PAX6; PVALB + Chand.

Source: `fig_noise_floor_family_v4.py`; tables in `..` (written by `../noise_floor_family.py`). Colours: `benchmark-post-hoc/manuscript_palette.tsv` (family level in A; class level in B, with fallback colours listed in the script for L5 ET, L6 CT, L6b, L5/6 NP, PC, VLMC, SMC, Endo, T Cell).
