# Full region-matched evaluation_summary run (mouse)

## Methods

We ran evaluation_summary.nf (b615c66d) on all sizes and cutoffs with the region rule. Emmeans used subsample_ref 500. A refit at 100, matching the previous run, gave identical coefficients. Output: `/space/grp/rschwartz/rschwartz/evaluation_summary.nf/2024-07-01/mus_musculus_region_split_refs_20studies_cap100_2026-12-18_region_matched_rule_full`. Tables: `/space/grp/rschwartz/rschwartz/benchmark-tracking/unattended/runs/evalsum_full_region_matched_20261221T0936/analysis`. Hashes: `manifest.json`. Per-cell-type tests were paired Wilcoxon tests on study means of per-sample F1, BH-adjusted.

## Results

The run exited 0. Every step had 0 wrong-region rows (`checks.json`). We found 19 studies and 206 samples (GSE199460.2 has no region). The GLMM log had no convergence warning.

Subclass means were 0.79 (Seurat), 0.74 (scVI RF) and 0.73 (scVI kNN) (`method_emmeans.tsv`). Pairwise odds ratios (Wald 95% CI, Tukey p; `method_contrasts.tsv`):

| Contrast | Subclass | Class |
|---|---|---|
| Seurat / RF | 1.32 (1.28–1.36), p<1e-15 | 1.28 (1.24–1.33), p<1e-15 |
| Seurat / kNN | 1.36 (1.31–1.40), p<1e-15 | 1.36 (1.32–1.41), p<1e-15 |
| RF / kNN | 1.03 (1.00–1.06), p=0.18 | 1.06 (1.03–1.10), p=0.0004 |

Region had no main effect (subclass p=0.56). SMART-Seq v4 region matched scored 0.58 on hippocampus. Matched whole cortex outperformed unsplit whole cortex, more so in hippocampus (OR 0.61 vs. 0.86). Larger references scored higher (500 vs. 50, OR 1.10).

Cajal-Retzius, L6b, SMC and CT were the lowest subclasses for every classifier (`celltype_worst.tsv`). Seurat was higher than scVI RF for microglia and oligodendrocytes, and higher than kNN for microglia (FDR<0.05). RF was higher than kNN on cortical glutamatergic, lower on astrocytes and oligodendrocytes.

## What changed

At emmeans 100, means decreased by 0.02 to 0.04. The Seurat advantage increased (subclass OR vs. RF 1.23 to 1.32). The RF over kNN gap at subclass is now nonsignificant (1.08, p<1e-13, to 1.03). Seurat over kNN on cortical glutamatergic became nonsignificant. Macrophage, now in one study, left the worst list.

## Open questions

Should GSE199460.2 get a region?
