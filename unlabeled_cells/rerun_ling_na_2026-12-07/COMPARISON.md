# Ling-2024 author-unlabeled cells: rerun and comparison

## Phase 1

The 10,485 Ling-2024 cells with the Gemma label "NA" carried cellclass, subclass and subtype "NA" in the authors' own
metadata (`/cosmos/data/downloaded-data/AD-meta/ling-2024/data/origianlData/BA46.jointMetadata.txt`, 1,228,450 rows,
every barcode matched one to one). Labeled cells agreed with the authors' cellclass in 100% of cells, so no label was lost
on import or by a join. The paper reports 1,217,965 nuclei (1,228,450 - 10,485), and its Methods describe discarding
doublet clusters after the scPred pass. Per donor (median over 191 donors), NA cells had fewer UMIs (3,391 vs 10,061),
fewer genes (1,958 vs 3,967) and more mitochondrial reads (4.5% vs 1.8%) than labeled cells.

## Phase 2

We fixed `scripts/build_unlabeled_queries.py` on branch fix-unlabeled-na (commit b86aeb2, worktree `/space/grp/rschwartz/rschwartz/annotation-benchmark-fix-unlabeled-na`): CTA rows
with an empty or "NA" label count as unlabeled. Unlabeled barcodes of the other 4 human and 7 mouse studies were unchanged.
The rebuilt Ling-2024 queries (`/cosmos/data/nextflow-eval-pipeline/unlabeled_queries/human_ratio_native_ling_na_2026-12-07`) held 10,485 unlabeled and 1,217,965 labeled cells; the benchmark queries gained
195 unlabeled cells. scVI probabilities of labeled cells matched the earlier run (maximum difference 8.6e-8). Predict, score
(cutoffs 0 and 0.25) and the cutoff rebuild wrote to `/cosmos/data/nextflow-eval-pipeline/predictions/human_unlabeled_paper_studies_ling_na_2026-12-07/ref_500` and `/cosmos/data/nextflow-eval-pipeline/results/human_unlabeled_paper_studies_ling_na_2026-12-07/gap_false/ref_500`; the rebuild reproduced cutoff 0.25 exactly.
Figure S4 / Note 5 producers ran on path-patched copies of the unlabeled-cells scripts in `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07`.

## Values that change (old -> new)

| Quantity | Text | Old | New | Source (new) |
|---|---|---|---|---|
| MAD AUC human genes (mean over studies) | supplement.md:91 | 0.775 | 0.754 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/mad_sweep_full/mad_auc.tsv` |
| MAD AUC human resid (mean over studies) | supplement.md:91 | 0.647 | 0.642 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/mad_sweep_full/mad_auc.tsv` |
| MAD AUC human umi (mean over studies) | supplement.md:91 | 0.759 | 0.738 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/mad_sweep_full/mad_auc.tsv` |
| classifier AUC human scvi_knn (Fig S4A label) | Figure S4A | 0.709 | 0.71 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/auc_vs_delta_f1.tsv` |
| classifier AUC human scvi_rf (Fig S4A label) | Figure S4A | 0.76 | 0.758 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/auc_vs_delta_f1.tsv` |
| classifier AUC human seurat (Fig S4A label) | Figure S4A | 0.682 | 0.69 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/auc_vs_delta_f1.tsv` |
| classifier AUC, max of mean over studies | supplement.md:88; manuscript.md:142 | 0.76 | 0.758 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/auc_vs_delta_f1.tsv` |
| human Scrublet: median % labeled doublets | supplement.md:95 | 1.1 | 0.8 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/doublets/doublet_fractions_summary.tsv` |
| human Scrublet: median % unlabeled doublets | supplement.md:95 | 9.4 | 5.5 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/doublets/doublet_fractions_summary.tsv` |
| human default mask: median % labeled flagged | supplement.md:104 | 1.06 | 1.01 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/mad_sweep_full/mad_sweep_summary.tsv` |
| human default mask: median % unlabeled flagged | supplement.md:104 | 13.9 | 8.4 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/mad_sweep_full/mad_sweep_summary.tsv` |
| human median % labeled unknown at optimum | (context) | 26.1 | 25.5 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/optimal_threshold.tsv` |
| human median % unlabeled unknown at optimum | (context) | 77.7 | 67.1 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/optimal_threshold.tsv` |
| human residual filter: median % unlabeled flagged | supplement.md:222 | 1.2 | 1.1 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/mad_sweep_full/mad_sweep_summary.tsv` |
| human rho scvi_rf labeled_unlabeled_run d_genes | supplement.md:93; Figure S4E | -0.254 | -0.248 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/confidence_qc/results/rho_summary.tsv` |
| human rho scvi_rf labeled_unlabeled_run d_umi | supplement.md:93; Figure S4E | -0.242 | -0.246 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/confidence_qc/results/rho_summary.tsv` |
| human rho scvi_rf with_unlabeled d_genes | supplement.md:93; Figure S4E | -0.254 | -0.251 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/confidence_qc/results/rho_summary.tsv` |
| human rho scvi_rf with_unlabeled d_umi | supplement.md:93; Figure S4E | -0.253 | -0.254 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/confidence_qc/results/rho_summary.tsv` |
| human scvi_knn optimal threshold median (Fig S4C dot) | Figure S4C | 0.827 | 0.882 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/optimal_threshold.tsv` |
| human scvi_rf optimal threshold median (Fig S4C dot) | Figure S4C | 0.8 | 0.775 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/optimal_threshold.tsv` |
| human scvi_rf optimal threshold range | Figure S4C | 0.750-0.960 | 0.700-0.960 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/optimal_threshold.tsv` |
| human seurat optimal threshold median (Fig S4C dot) | Figure S4C | 0.983 | 0.969 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/optimal_threshold.tsv` |
| human seurat optimal threshold range | Figure S4C | 0.955-1.000 | 0.949-1.000 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/optimal_threshold.tsv` |
| human studies excluded from mito and combined MAD | supplement.md:91 | none | Ling-2024 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/mad_sweep_full/mad_auc.tsv` |
| human studies in MAD AUC | supplement.md:91 | 3 | 4 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/mad_sweep_full/mad_auc.tsv` |
| human studies in MAD AUC genes | supplement.md:91 | 3 | 4 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/mad_sweep_full/mad_auc.tsv` |
| human studies in MAD AUC resid | supplement.md:91 | 3 | 4 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/mad_sweep_full/mad_auc.tsv` |
| human studies in MAD AUC umi | supplement.md:91 | 3 | 4 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/homo_sapiens/mad_sweep_full/mad_auc.tsv` |
| human studies in classifier AUC | supplement.md:84,245 | 3 | 4 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/auc_vs_delta_f1.tsv` |
| median % labeled unknown at optimum (all rows) | supplement.md:88; manuscript.md:146 | 26.6 | 26.1 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/optimal_threshold.tsv` |
| median % unlabeled unknown at optimum (all rows) | supplement.md:88; manuscript.md:146 | 77.8 | 69.0 | `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/optimal_threshold.tsv` |

Unchanged: MAD AUC human combined (mean over studies), MAD AUC human mito (mean over studies), classifier AUC, min of mean over studies, human combined MAD optimal k median, human combined MAD optimum: median % labeled flagged, human combined MAD optimum: median % unlabeled flagged, human rho scvi_knn labeled d_mito, human rho scvi_knn labeled_unlabeled_run d_mito, human rho scvi_knn with_unlabeled d_mito, human rho scvi_rf labeled d_genes, human rho scvi_rf labeled d_mito, human rho scvi_rf labeled d_umi, human rho scvi_rf labeled_unlabeled_run d_mito, human rho scvi_rf with_unlabeled d_mito, human rho seurat labeled d_mito, human rho seurat labeled_unlabeled_run d_mito, human rho seurat with_unlabeled d_mito, human scvi_knn optimal threshold range, human studies in MAD AUC combined, human studies in MAD AUC mito, human studies in combined MAD optimum, optimal threshold max, optimal threshold min. Old sources are the same paths under `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells`.

## NUM-005, NUM-006, NUM-007

NUM-005: human studies analysed 3 -> 4, so ten -> eleven studies (12 deposit unlabeled cells; GSE180670 is not a query).
NUM-006: mean AUC over studies 0.676-0.76 -> 0.676-0.758.
NUM-007: classifier optimum 69.0% / 26.1%; combined MAD (human) 78.0% / 27.4%.

## Caveats

Ling-2024's Gemma matrices contain no chrM genes, so it has no % mito value. By Rachel's decision of 2026-12-08 we left
Ling-2024 out of the mito and combined MAD filters (its combined distance would otherwise omit mito without notice) and kept
it in the classifier panels and the count, gene and residual MAD filters (`CHANGES_ling_mito.md`). The
Seurat whole_cortex reference cache was rewritten on 2026-11-06, after the original run. AUCs pool cells within a study
before the mean over studies, as in the producers. Scrublet doublet AUROC was not rerun.

Figure: `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/unlabeled_cutoff_v4_ling_na.png`. Manifest: `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/manifest.json`.

## Recheck by the ling_fix agent (2026-12-08)

The run_rest2.sh chain (tmux ling_na_rest2) ran mad_optimal_k, doublet_fractions, cell_qc and confidence_qc. fig_s4_v4 then failed because auc_vs_delta_f1.tsv was missing. run_rest3.sh (written by another session) added `fig_manuscript_unlabeled.py --qc v2` and finished the chain at 18:34 (`logs/run_rest3.log`). The values above come from that run.

Preflight (`/space/grp/rschwartz/rschwartz/benchmark-tracking/docs/preflight_2026-12-07/preflight_2026-12-05/RESPONSE.md`):
- NUM-005: the human studies analysed rose from 3 to 4, so the total rises from ten to eleven. The supplement.md:80–81 #open can close once the text says eleven.
- NUM-006: the range 0.68–0.76 still holds at two decimals (0.676–0.758).
- NUM-007: the RESPONSE claim that 78.0% / 27.4% holds for both filters no longer holds. The classifier optimum is now 69.0% / 26.1%; combined MAD stays 78.0% / 27.4% because Ling is excluded.

Figure S4B: the human combined MAD mean AUC stays 0.791 (three studies), and it still exceeds every human classifier AUC (scVI RF 0.758, scVI kNN 0.71, Seurat 0.69). Counts fell 0.759 → 0.738 and genes 0.775 → 0.754, so genes MAD now sits just below scVI RF (it was above). Had Ling been kept in combined, with mito silently omitted, its AUC of 0.734 would give a mean of 0.777.

Values that exclude Ling-2024: MAD AUC mito and combined (3 studies); combined MAD optimum (78.0 / 27.4, k 1.89); mad_optimal_k rows mad_mito and mad_combined; Figure S4B mito and combined curves, default points and the combined label; and the confidence rho for pct_mito, d_mito and d_combined (Figure S4E % mito and Combined). Ling stays in the counts, genes, residual, classifier, Scrublet and default-mask values.
