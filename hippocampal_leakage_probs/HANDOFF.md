# Handoff: mouse hippocampal leakage (2026-10-28)

## Problem

Since sc-annotation-pipeline v2.1.1, the mouse reference is subsampled per renamed subclass. The merged L2/3-6 IT subclass therefore gets as many reference cells as each of the five hippocampal subclasses. The production kNN classifier (100 cells per type) called most cortical excitatory neurons hippocampal. The old benchmark hid this, because it collapsed predictions to the author label level ("Excitatory" became "Glutamatergic") and saved no probabilities.

## What we did

1. We reran mouse predict once with annotation-benchmark (seven queries, four references, 50/100/500 cells per type, scvi_rf, scvi_knn, seurat), saving per-cell probabilities (run_predict.sh).
2. We scored the predictions twice at cutoffs 0 and 0.5 (run_score.sh). The first scoring used the current hierarchy (no split). The second used branch split-glutamatergic-family, which divides the family Glutamatergic into Cortical glutamatergic and Hippocampal glutamatergic. Coarse author labels were mapped by study region.
3. analyze.py computed leakage, and glmm_rank.R refitted the ordered beta GLMM on family macro F1.

## Results

Cortical excitatory cells called hippocampal, whole cortex reference, cutoff 0 (leakage_probs.tsv):

| Method | 50 | 100 | 500 |
|---|---|---|---|
| kNN | 76.5% | 64.7% | 40.4% |
| RF | 21.5% | 9.2% | 7.1% |
| Seurat | 0.1% | 0.2% | 0.1% |

At 100 cells, kNN leakage was 71% in GSE124952, 48% in GSE181021.2 and 39% in GSE214244.1. RF leakage was 8% to 10% in each, and Seurat leakage was under 1%. At most 5.9% of hippocampal cells were called cortical.

The split lowered kNN family macro F1 by 0.013 to 0.025 and the other methods by at most 0.009 (family_macro_f1.tsv). The rankings did not change: kNN, Seurat, RF; and 500, 100, 50 cells (glmm_rank.tsv). Macro F1 barely moved because only these three studies have coarse cortical excitatory labels, and those cells are one family among many in each sample's macro average. Leakage, not macro F1, is the measure that shows the problem.

## Actions already taken

- Production mouse now uses RF at 500 cells per type: release v2.1.3, live in /space/grp/Pipelines/sc-annotation-pipeline.
- Gemma GSE152715.1 and .2 were the only kNN uploads. Their kNN annotations were replaced with v2.1.3 RF annotations, and their pseudobulks were rebuilt (../knn_hippocampal_production_census/).
- A Seurat probability-path bug in annotation-benchmark predict was fixed (PR #1). It affected only this run.

## Open decisions

1. **Mouse default.** Seurat has almost no leakage and ranks second. RF at 500 has about 7% leakage. One option is to make Seurat the mouse default once v2.2.0 (PR #52) is released.
2. **Split taxonomy.** Adopted 2026-10-29: manuscript-server is merging the branch, scoring all eight cutoffs and rerunning the mouse summary (old vs new numbers to split_switch_numbers.tsv; F1 effect in compare_f1_summary.tsv). Earlier question: should the paper adopt it? If so, merge the branch (2d3ce91, pushed to origin 2026-10-28, not merged) and decide on the following points:
   - Cajal-Retzius cells are their own family.
   - Subicular, RHP and PPP types follow their subclass into the cortical family.
3. **Manuscript.** Supplementary Note 7 ("rarely assigned") and its hippocampal leakage figure (now Figure S5) came from the old collapsed scoring and need this result. The abstract no longer ranks mouse methods (sc-manuscript 0ccaa5a), and the Results still report mouse kNN on macro F1. Findings were sent to the manuscript-server session; nothing has been edited in sc-manuscript yet.
4. **Cutoffs.** Only cutoffs 0 and 0.5 were scored. The probabilities are saved, so all eight cutoffs can be scored without rerunning predict.

## Files

- Results: /cosmos/data/nextflow-eval-pipeline/results/annotation-benchmark-mm-probs-2026-10-28/ (predict/, score_nosplit/, score_split/).
- Analysis (this folder): README.md, leakage_probs.tsv, leakage_probs.png, family_macro_f1.tsv, glmm_rank.tsv, manifest.json (input sha256).
- Production census, rerun and Gemma logs: /space/grp/rschwartz/rschwartz/benchmark-post-hoc/knn_hippocampal_production_census/.
