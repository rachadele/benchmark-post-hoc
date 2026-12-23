# Merge rule on the deployed reference only

## Aim

We applied the merge rule from `../README.md` to the deployed classifier alone (scVI RF, whole cortex reference, 500 cells per type, cutoff 0), as Rachel decided on 2026-12-10, instead of averaging over 11 references.

## Methods

`deployed_rule.py` read only the cached tables in `..` (`confusion_pairs.tsv`, `confusion_pairs_by_study.tsv`, `merge_pairs.tsv`, `f1_groups.tsv`, `de_by_type.tsv`, `today_merges_vs_rule.tsv`); no prediction files were read. Sibling types A and B were pooled when max(A to B, B to A), averaged per sample, then per study, then across studies, was at least X, and at least two studies reached X (per-study maximum over both directions). X was 15, 25 and 35%. DE type counts came from mapping benchmark types to the v2.2.0 pipeline labels. Rerun durations were read from the subclassvasc DE log and Gemma console logs (paths in `rerun_needs.tsv`).

## Results

Only Pericyte with VLMC passed, at every X (53% of pericyte cells called VLMC, in CMC and Mathys-2023; `pair_table.tsv`). SMC to VLMC (18%) reached 15% in one study only. L6 CT with L6b (13%) and Chandelier with PVALB (10%) stayed below 15% on average, although two studies reached it. The rule gave 20 DE types at all three thresholds, compared with 18 for today's four-way vascular merge and 21 with no merge (`groups_by_x.tsv`); Endothelial and SMC stay separate. Deployed F1 increased from 0.47 (Pericyte) and 0.92 (VLMC) to 0.98 merged (`group_effects.tsv`). DE agreement for a Pericyte with VLMC group has not been measured. The four-way merge changed DE agreement (Spearman ρ) for Pericyte from 0.67 to 0.82 and for VLMC from 0.61 to 0.24. The data cannot test IT, Lamp5 or Sst pooling (no reference splits them), or merges involving Macrophage, Myeloid, B cell or Erythroid (no author cells). VLMC has author labels in one study, so only the Pericyte to VLMC direction supported the merge.

Figure: `../figure/merge_rule_human.png` (the old `fig_confusion_deployed.png` was removed 2026-12-11).

Figure. Percentage of each author subclass's cells (rows; number of studies in brackets) that the deployed classifier assigned to each predicted subclass (columns), averaged per sample, then per study, then across studies. Grey boxes mark lineages; grey cells were not computed. Bold values are off-diagonal and at least 15%. Red boxes outline pairs that pass the rule at X = 15, 25 and 35%. Only Pericyte with VLMC passes; SMC to VLMC (18%) reaches 15% in one study only.

## Files

`pair_table.tsv`, `groups_by_x.tsv`, `group_effects.tsv`, `rerun_needs.tsv`, `manifest.json` (sha256 of inputs and outputs).
