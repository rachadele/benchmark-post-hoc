# One merge rule for human subclasses

## Aim

We tested one rule for pooling sibling subclasses: pool two types when classifiers call one as the other in at least X% of its cells (X = 15, 25 or 35%), with at least two studies reaching X. The claim is that every reported type is then one the pipeline can separate.

## Methods

`build_counts.py` read each scVI RF prediction file (500 cells per type, threshold 0, 11 references, 911 samples, nine studies) once, from the sha256 manifest of the relabel rescore, and wrote author by predicted subclass counts per sample. `merge_rule.py` computed, for every ordered sibling pair within five lineages, the proportion of A's cells called B, per sample, then per study, then across studies. Settings were the whole cortex reference (deployed), the mean over all 11 references (main rule, which counts confusion caused by a type missing from a reference) and only references that contain A (secondary). Reference coverage came from `ref_support` in label_results. F1 was computed per sample for each type and each merged pair. DE agreement and DE gene counts (adj.P.Val < 0.05, eight contrasts) came from the psychENCODE-reanalysis v2.2.0 and subclassvasc runs. `fig_confusion.py` drew the heatmap.

## Results

Over all references the rule pooled Pericyte, SMC and VLMC (Pericyte to VLMC 70%, SMC to VLMC 51%) and Microglia with T cells (56%, because nine references lack T cells) at every threshold, plus L6 CT with L6b at 15% (16%) (`merge_pairs.tsv`, `versions.tsv`). Restricted to references that contain the type, only Pericyte with VLMC (18%) and L6 CT with L6b passed, and only at 15%. Endothelial cells never passed (at most 9%). IT, Lamp5 and Sst pooling have no split in any benchmark reference, so the data cannot test them. Across the 17 types that match one author type, deployed F1 correlated with DE agreement (Spearman 0.61, p = 0.009). Maximum sibling confusion over all references correlated negatively (-0.51, p = 0.037) (`de_vs_benchmark_correlation.tsv`).

![](figure/merge_rule_human.png)

Figure. Percentage of each author subclass's cells (rows; number of studies in brackets) assigned to each predicted subclass within its lineage (red boxes), averaged per sample, then per study, then across studies. Panel A shows the deployed whole cortex reference. Panel B averages over 11 references. Grey cells were not computed. Bold values are at least 15% off the diagonal. Pericyte and SMC cells went mostly to VLMC once references without them were included; T cells went to microglia.

## Files

Tables: `confusion_pairs.tsv` (and `_by_study`), `f1_groups.tsv`, `merge_pairs.tsv`, `today_merges_vs_rule.tsv`, `versions.tsv`, `de_by_type.tsv`, `de_gene_counts.tsv`, `de_vs_benchmark_correlation.tsv`. Provenance: `manifest.json`, `counts_manifest.json`, `manifest_fig.json`, `MANIFEST.sha256`. `counts_scvi_rf_500.tsv.gz` is not tracked.
