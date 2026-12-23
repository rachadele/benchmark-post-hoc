# F1-distribution merge rule

## Methods

`f1_distribution_merge.py` set the cutoff to the lower bound of the 95% bootstrap interval of the median deployed F1 across types with author cells (5,000 resamples of types, seed 1; F1 from `../below_median/below_median_types.tsv`). The lowest-F1 label below the cutoff merged with the family label its cells were most often called, if their pairwise confusion exceeded the noise floor (human 4.7%, `../noise_floor_family/floor.tsv`; mouse 9.6%, `../../merge_rule_mouse/threshold.tsv`). F1 was recomputed and the loop repeated with the cutoff fixed.

## Results

Cutoffs were 0.78 (human) and 0.51 (mouse). Human merged the four vascular types (F1 0.82), L6b + L6 CT (0.82) and PVALB + Chandelier (0.83). Mouse merged Macrophage + Microglia (0.99) and Pericyte + Endothelial (0.97). All merged pairs exceeded the floor (`f1_distribution_merges.tsv`).
