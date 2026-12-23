# Condition effects on F1 within studies

## Methods

We compared per-sample subclass macro F1 between control and perturbed samples within each query study, at the default configuration (scVI RF, whole cortex reference, 500 reference cells per type, cutoff 0). Differences are control minus group, so a positive value means lower F1 in the perturbed group. When both groups had at least three samples we used a Wilcoxon rank-sum test, with Benjamini-Hochberg adjustment applied separately to study-level and cell-type tests. Smaller comparisons report effect size and n only; comparisons against a single control are descriptive. Inputs were the deployed `homo_sapiens_three_classifier_cmc_only` and `mus_musculus_split_taxonomy` summaries (`manifest.json`). `./run.sh` regenerates every TSV and the figure.

## Condition definitions

`condition_rules.tsv` lists the field, control value, groups and n for each study. Human studies follow Figure 2D (control vs each `disease` value). GSE180928.1 and GSE211870 contain controls only. Mouse definitions differ from Figure 2D's `treatment_state` coding in three studies. In GSE124952 only saline mice served as controls, because the three untreated mice were 3 weeks old and the rest 8-10 weeks (`excluded.tsv`). In GSE199460.2 we used sample names (CTL vs EAE), because Gemma's `disease` field contradicted them for two samples and Figure 2D coded all five as one condition. In GSE214244.1, which Figure 2D coded as untreated, we compared genotypes (App NL-G-F vs wild type).

## Results

No tested difference was significant after adjustment (`study_condition_effects.tsv`, `celltype_condition_effects.tsv`). GSE144136 and GSE174332 are being rescored with new relabel tables.

## Figure

`condition_effects.png`. (A) Per-sample macro F1 by condition within each study; (B, C) control minus group difference in mean per-sample F1 per cell type (rows) and contrast (columns), human (B) and mouse (C). In A, each dot is a sample, grey boxes are controls, blue boxes human disease groups and red boxes mouse perturbation groups; n per group is in `condition_rules.tsv`. In studies with two groups the control sits between them, so each bracket joins one group to its control. Brackets give the Benjamini-Hochberg adjusted Wilcoxon p (* < 0.05, ** < 0.01, *** < 0.001; ns: adjusted p ≥ 0.05); not tested: fewer than three samples in either group, including the single-control GSE247339 comparisons. In B and C, red means lower F1 in the perturbed group. The colour range is set by tested differences, and larger descriptive values saturate. Dots mark descriptive cells from contrasts too small to test (at least one sample per group); grey cells were absent, or had fewer than three samples per group in a tested contrast. The strip beside each cell type gives its palette colour (its own, else its class or family colour; dark grey for the global-level author label "Neuron"), and cell types are ordered by family and class. We ran 120 cell-type tests; the smallest adjusted p was 0.74 (`caption_numbers.json`). Condition had no consistent effect on F1 within studies.
