# Merge threshold from a noise floor

## Aim

We derived the sibling-merge threshold X from the confusion between cell types that should not merge, in place of the arbitrary 15, 25 and 35% thresholds (`../deployed_only/`).

## Methods

`noise_floor.py` read the cached per-sample counts (`../counts_scvi_rf_500.tsv.gz`; scVI RF, deployed whole_cortex reference, 500 cells per type, cutoff 0). For each ordered pair, the proportion of author A cells called B was computed per sample, averaged per study and then across studies; the pair statistic s was the maximum over both directions. Noise pairs were the 240 cross-lineage pairs plus seven sibling pairs with deployed F1 of at least 0.9 for both types and s below 5%. X was the 99th percentile of s over noise pairs. Intervals came from 2,000 bootstrap resamples of samples within each study. Pairs were pooled when s ≥ X and at least two studies reached X. Raw reference labels came from the git-tracked `annotation-benchmark/meta/census_map/census_terms_homo_sapiens_2024-07-01.tsv` and the pipeline rename table.

## Results

The noise statistic had median 0, 95th percentile 0.7% and 99th percentile 4.8% (bootstrap interval 2.0 to 8.8%; `threshold.tsv`, `noise_levels.tsv`). We chose the 99th percentile because most noise pairs had no confusion, which put the 95th percentile at 0.7%. The top of the noise tail was author endothelial cells called oligodendrocytes (12%, nine studies). At X = 4.8% the rule pooled Pericyte + VLMC, L2/3-6 IT + L5 ET, L6 CT + L6b, LAMP5 + SNCG + PAX6 and PVALB + Chandelier, giving 15 DE types (today 18, no merge 21; `groups.tsv`). Endothelial + VLMC exceeded X in one study only. The SMC and Endothelial pairs had intervals spanning X (`candidates.tsv`, `fig_noise_floor.md`).

Only Ma et al. 2022 (dlPFC, also pooled into whole_cortex) splits IT cells (L2/3 IT and L6 IT); the rename table maps both to L2/3-6 IT. No reference has Lamp5 Lhx6 or Sst Chodl. Ma et al. has five immune types, which the pipeline keeps; SEA-AD and Jorstad have microglia only (`reference_splits.tsv`).

## Files

`noise_floor.py`, `threshold.tsv`, `noise_levels.tsv`, `pairs_all.tsv`, `candidates.tsv`, `groups.tsv`, `reference_splits.tsv`, `fig_noise_floor.png`, `fig_noise_floor.md`, `manifest.json`, `MANIFEST.sha256`.
