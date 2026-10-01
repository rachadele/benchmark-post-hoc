# unlabeled-cutoff-eval

Can the classifiers' probability cutoff flag the cells the authors left unannotated, without losing labeled cells? This repo reads the mouse eval-pipeline runs that put each sample's unannotated cells back into the queries, at their native ratio. Those runs come from branch `unlabeled-cells-cutoff` in `nextflow_eval_pipeline-worktrees/census-map-fixes`. The ratios come from `mask-annotation-overlap/results/gemma_qc/qc_labeled_vs_unlabeled/unlabeled_ratio_by_study.tsv`, and that repo also characterizes the unannotated cells themselves.

These analyses moved here from `mask-annotation-overlap` (its `results/eval_cutoff/`, up to commit ea8a296). The earlier history is in that repo.

## Run

`nextflow run main.nf` (add `-profile slurm` for SLURM). Commit `bin/` first so each `results/<analysis>/manifest.json` records the code commit, then commit `results/`. The input paths are `params.unknown_rate_results` and `params.rebuilt_cutoffs` in `nextflow.config`.

All four read output of the eval-pipeline cutoff test (branch `unlabeled-cells-cutoff` in `nextflow_eval_pipeline-worktrees/census-map-fixes`). That test adds each sample's unlabeled cells, at its native ratio, to the mouse benchmark queries.

| Analysis | Script / process | Built from | Question |
|---|---|---|---|
| `unknown_rate/` | `bin/unknown_rate.py` / `UNKNOWN_RATE` | The cutoff 0.25 run: `/cosmos/data/nextflow-eval-pipeline/results/census-map-fixes_with_unlabeled_test/mus_musculus/ratio_native/ref_500/cutoff_0.25` (`params.unknown_rate_results`) | What share of labeled and unlabeled cells does the cutoff call unknown, and how does that change with the cutoff? |
| `cutoff_tradeoff/` | `bin/cutoff_tradeoff.py` / `CUTOFF_TRADEOFF` | The cutoff 0 run re-scored at every cutoff: `.../ratio_native/ref_500/cutoff_0/rebuilt_cutoffs` (`params.rebuilt_cutoffs`, made by the eval repo's `scripts/rebuild_cutoff_metrics.py`) | How do F1 and the unknown rates trade off as the cutoff rises? |
| `cutoff_tradeoff_by_celltype/` | `bin/cutoff_tradeoff_by_celltype.py` / `CUTOFF_TRADEOFF_BY_CELLTYPE` | The same rebuilt cutoff 0 run | The same, per subclass |
| `cutoff_pareto_by_celltype/` | `bin/cutoff_pareto_by_celltype.py` / `CUTOFF_PARETO_BY_CELLTYPE` | `cutoff_tradeoff_by_celltype/cutoff_tradeoff_by_celltype.tsv` | Where does the cutoff pay off for each subclass? |

## Figures

`unknown_rate/figures/unknown_rate_by_method.png` shows the share of cells called unknown at cutoff 0.25, pooled over queries, for labeled (green) and unlabeled (orange) cells. scvi_knn and seurat call almost no cells unknown (unlabeled 0.3% and 1.5%, labeled 0.1%), while scvi_rf calls 40.2% of unlabeled and 12.1% of labeled cells unknown (`unknown_rate_by_method.tsv`). `unknown_rate_by_study.png` splits the same rates by study.

`unknown_rate/figures/unknown_rate_roc.png` moves the cutoff from 0 to 1, re-applying it to each cell's saved top-class probability, and plots the true positive rate (unlabeled called unknown, y) against the false positive rate (labeled called unknown, x). Stars mark cutoff 0.25 and circles mark Youden's J. At a labeled loss of 5%, the cutoffs are 0.41 (scvi_knn), 0.19 (scvi_rf) and 0.49 (seurat), and they catch 13%, 14% and 29% of unlabeled cells (`matched_labeled_rate.tsv`). Youden's J weights a lost labeled cell the same as a caught unlabeled one, so its cutoffs lose 33 to 41% of labeled cells (`youden_cutoff.tsv`).

`cutoff_tradeoff/figures/cutoff_tradeoff.png` has one panel per method, with the cutoff from 0 to 0.95 on the x axis. The solid green line is mean macro subclass F1 of labeled cells, the dashed green line the labeled cells called unknown, and orange the unlabeled cells called unknown. At cutoff 0.5, seurat keeps macro F1 at 0.808 (0.825 at cutoff 0) while calling 30.0% of unlabeled and 5.2% of labeled cells unknown (`cutoff_tradeoff.tsv`).

`cutoff_tradeoff_by_celltype/figures/cutoff_tradeoff_by_celltype.png` splits that trade-off by subclass (at least 500 labeled cells). Rows are methods. Columns are each subclass's F1, the fraction of its labeled cells called unknown, and the fraction of unlabeled cells predicted as that subclass that are called unknown, and each column has its own y axis label. `per_subclass/<subclass>.png` repeats `cutoff_tradeoff.png` for one subclass at a time.

`cutoff_pareto_by_celltype/figures/cutoff_pareto_by_celltype.png` plots caught minus lost against the cutoff per subclass, and `cutoff_roc_by_celltype.png` plots caught against lost. Stars mark the peak of the gap (`best_cutoff_by_celltype.tsv`).
