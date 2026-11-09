# Chance-level null for DE agreement correlations

## Aim

We estimated the DE agreement expected by chance (sc-manuscript DE section, Supplementary Note 8).

## Methods

de_permutation_null.py read the limma-voom results of psychENCODE-reanalysis/results_v2.1.2_limma and the published DEGs of Emani et al. (2024). It recomputed two sets of matched correlations and asserted that each one equalled its source table. In the first set, we correlated our moderated t statistics with the published signed Wald statistics (72 cell type × contrast pairs per arm: author labels, pipeline subclass, pipeline class). In the second, we correlated log2 fold changes from author-label DE with those from pipeline-label DE at the subclass level (216 pairs). The observed statistic was the mean ρ over matched pairs, without pooling genes or weighting.

For the mismatched cell type null, we permuted within each contrast which table of the second analysis each cell type was paired with, then averaged ρ over all pairs (10,000 permutations, seed 42). We also summarized ρ over all mismatched pairs. For the gene-shuffle null, we permuted gene labels within each matched pair (1,000 permutations). Empirical p was (1 + count of null means ≥ observed) / (1 + permutations).

To check that the matched advantage did not reflect cell abundance, matched_effect_adjusted.py fitted, for each arm, an ordinary least-squares model of per-pair ρ on matched status, log10 median cells per donor of both cell types and contrast, with standard errors clustered by cell type. From that model we took marginal means for matched and mismatched pairs at the mean cells per donor, averaged over contrasts. Cells per donor came from psychENCODE-reanalysis celltype_f1_cells.tsv, the single table behind Figure 4: the median cell count over every donor in that cell type's DE model across all eight cohorts, zeros excluded (author, pipeline subclass and pipeline class rows; psychENCODE-reanalysis/docs/DE_AGREEMENT_DECISIONS.md). Published cell counts were not available, so we used the same table's value for our author type of that name. The earlier CMC-only values are in matched_effect_adjusted_case_cohorts.tsv.

## Results

Matched means exceeded every permuted mean in both nulls (null_summary.tsv). Under the mismatched null, the mean ρ was 0.26 ± 0.01 against the published results for author labels (observed 0.49) and 0.38 ± 0.01 between author-label and pipeline-label DE (observed 0.83). Gene-shuffled means were 0.00. Mismatched cell types still correlated with a mean ρ of 0.24 against the published results and 0.34 between our two analyses (pairs.tsv). This indicates that about half of the agreement with the published results reflects disease or covariate signal shared across cell types. Adjusting for cells per donor and contrast changed the mean ρ little. Between our two analyses, the adjusted means were 0.81 (95% CI 0.75 to 0.87) for matched and 0.34 (0.31 to 0.37) for mismatched pairs (observed 0.83 and 0.34). Against the published results, adjusted matched means were 0.49, 0.47 and 0.45 for author labels, pipeline subclass and pipeline class, and mismatched means were 0.24, 0.22 and 0.22 (matched_effect_adjusted.tsv). Permutation means are in null_means.tsv.gz. manifest.json records input and output sha256.
