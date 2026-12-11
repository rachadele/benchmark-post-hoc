# Merge rule for mouse subclasses (aggregated reference)

## Aim

We applied the human merge rule (`../merge_rule/noise_floor_cross_only/`) to mouse, using the deployed aggregated reference (`whole_cortex`; scVI RF, 500 cells per type, cutoff 0, subclass level) as Rachel requested on 2026-12-10.

## Methods

`build_counts.py` read the 272 mouse scVI RF prediction files (four references, 68 samples, seven studies; run `annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs`) once from the sha256 manifest of the relabel rescore and wrote per-sample author by predicted counts. `merge_rule_mouse.py` computed, for each pair, the proportion of author A cells called B per sample, then per study, then across studies, and took the larger direction. Families came from `family_cell_type` in the mouse pipeline rename table; same-family pairs were candidates and cross-family pairs were assumed distinct. The floor was the 99th percentile of the assumed-distinct pairs, with 2,000 bootstrap resamples of samples within studies. A pair passed when it exceeded the floor overall and in two or more studies. Reference coverage came from census cell counts, checked against `ref_support`.

## Results

The floor was 9.6% (95% CI 6.2 to 14.8%), or 7.2% without pairs confused in one study only (`threshold.tsv`, `percentiles.tsv`). Oligodendrocyte and OPC (20%) and OPC and neural stem cell (11%) set it. Only microglia and macrophage passed (85%, five studies). Merging increased F1 from 0.68 to 0.99 (`candidates.tsv`). Mouse author labels lacked subclass-level neurons, VLMC and SMC, so 16 of 26 types had no testable pair (`author_cells_by_study.tsv`). The aggregated reference contained all 26 types; the motor cortex atlas held 8,408 macrophages and 55 microglia (`coverage.tsv`).

![](../merge_rule/figure/merge_rule_mouse.png)

Caption: `fig/fig_merge_rule_mouse.md`. Provenance: `manifest.json`, `counts_manifest.json`, `fig/manifest.json`, `MANIFEST.sha256`.
