# fig_noise_floor_cross_only.png

![](fig_noise_floor_cross_only.png)

**What it is.** Panel A shows confusion (the larger of A to B and B to A; per sample, then per study, then across studies) for the 240 cross-lineage assumed-distinct pairs (bottom row) and for the sibling candidate pairs (labelled rows, 95% bootstrap intervals over samples within study). Panel B shows each candidate's deployed F1 for the two types separately (open circles) and merged (bar).

**How to read it.** The dashed line marks the 99th percentile of the assumed-distinct pairs (4.9%) and the dotted line the 95th (0.1%). Colour classes each candidate interval against the 99th percentile. Circles pass the rule (s above the 99th percentile in two or more studies); diamonds fail it. The numbers 1 to 3 mark the three highest assumed-distinct pairs. The x axis is linear below 1% and logarithmic above. A grey merged bar means merging gained less than 0.02 F1 over the better of the two types.

**What it shows.** The same five sibling groups passed as with the old floor. The 99th percentile rests on three pairs, each driven by one study and one to 23 cells; without them it falls to 1.9%. Only Pericyte–VLMC and LAMP5–SNCG gained at least 0.02 F1 from merging.

Source: `noise_floor_cross_only.py`; data `candidates.tsv`, `pairs_all.tsv`, `percentiles.tsv`, `top10_assumed_distinct.tsv`.
