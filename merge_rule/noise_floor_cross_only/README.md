# Merge threshold from cross-lineage assumed-distinct pairs

## Aim

The earlier floor (`../noise_floor/`) included seven sibling pairs chosen for low confusion, which made it circular. We rebuilt it from the 240 cross-lineage pairs only and renamed "noise pairs" to "assumed-distinct pairs".

## Methods

`noise_floor_cross_only.py` (changed copy of `../noise_floor/noise_floor.py`) read only cached tables: `../counts_scvi_rf_500.tsv.gz`, `../f1_groups.tsv`, `../de_by_type.tsv`. The pair statistic s and the 2,000-resample bootstrap over samples within study were unchanged. We computed the 90th, 95th and 99th percentiles and the maximum of s, with and without the three highest pairs. Rules used strict inequalities (s above the floor) so that a zero floor did not pass every pair. F1 gain was merged F1 minus the higher single-type F1.

## Results

The 99th percentile was 4.9% (bootstrap 1.5 to 9.1%), the 95th 0.15% and the 90th 0 (`percentiles.tsv`). The three highest pairs each came from one study: Oligo–SMC (one SMC cell, CMC), Oligo–Endo (23 cells, GSE180928.1) and PVALB–Micro (two cells, GSE180928.1) (`top10_assumed_distinct.tsv`). Without them the 99th percentile was 1.9%. At the 99th percentile with two studies the rule pooled the same five groups as before (15 DE types). Lower percentiles merged whole lineages (`sensitivity.tsv`). Of the five pooled pairs only Pericyte–VLMC gained at least 0.02 F1 (`candidates.tsv`).

## Files

`noise_floor_cross_only.py`, `threshold.tsv`, `percentiles.tsv`, `top10_assumed_distinct.tsv`, `pairs_all.tsv`, `candidates.tsv`, `sensitivity.tsv`, `fig_noise_floor_cross_only.png` (caption `fig_noise_floor_cross_only.md`), `manifest.json`, `MANIFEST.sha256`.
