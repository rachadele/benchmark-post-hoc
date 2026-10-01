# unlabeled-cutoff-eval

Can the classifiers' probability cutoff flag the cells the authors left unannotated, without losing labeled cells? This repo reads the mouse eval-pipeline runs that put each sample's unannotated cells back into the queries, at their native ratio. Those runs come from branch `unlabeled-cells-cutoff` in `nextflow_eval_pipeline-worktrees/census-map-fixes`. The ratios come from `mask-annotation-overlap/results/qc_labeled_vs_unlabeled/unlabeled_ratio_by_study.tsv`, and that repo also characterizes the unannotated cells themselves.

These analyses moved here from `mask-annotation-overlap` (its `results/eval_cutoff/`, up to commit ea8a296). The earlier history is in that repo.

## Run

`nextflow run main.nf` (add `-profile slurm` for SLURM). Commit `bin/` first so each `results/<analysis>/manifest.json` records the code commit, then commit `results/`. The input paths are `params.per_cell_results` and `params.rebuilt_cutoffs` in `nextflow.config`.

All three read output of the eval-pipeline cutoff test (branch `unlabeled-cells-cutoff` in `nextflow_eval_pipeline-worktrees/census-map-fixes`). That test adds each sample's unlabeled cells, at its native ratio, to the mouse benchmark queries.

| Analysis | Script / process | Built from | Question |
|---|---|---|---|
| `cutoff_tradeoff/` | `bin/cutoff_tradeoff.py` / `CUTOFF_TRADEOFF` | The cutoff 0 run re-scored at every cutoff: `.../ratio_native/ref_500/cutoff_0/rebuilt_cutoffs` (`params.rebuilt_cutoffs`, made by the eval repo's `scripts/rebuild_cutoff_metrics.py`) | How do F1 and the unknown rates trade off as the cutoff rises? |
| `cutoff_tradeoff_by_celltype/` | `bin/cutoff_tradeoff_by_celltype.py` / `CUTOFF_TRADEOFF_BY_CELLTYPE` | The same rebuilt cutoff 0 run | The same, per subclass |
| `confidence_distribution/` | `bin/confidence_distribution.py` / `CONFIDENCE_DISTRIBUTION` | The cutoff 0.25 run's per-cell tables: `.../ratio_native/ref_500/cutoff_0.25` (`params.per_cell_results`; confidence is saved whatever the cutoff) | Do unlabeled cells get lower classifier confidence than labeled cells, per study, and how many can a cutoff catch per labeled cell lost? |

## Figures

`cutoff_tradeoff/figures/cutoff_tradeoff.png` has one panel per method, with the cutoff from 0 to 0.95 on the x axis. The solid green line is mean macro subclass F1 of labeled cells, the dashed green line the labeled cells called unknown, and orange the unlabeled cells called unknown. At cutoff 0.5, seurat keeps macro F1 at 0.808 (0.825 at cutoff 0) while calling 30.0% of unlabeled and 5.2% of labeled cells unknown (`cutoff_tradeoff.tsv`).

`cutoff_tradeoff_by_celltype/figures/cutoff_tradeoff_by_celltype.png` splits that trade-off by subclass (at least 500 labeled cells). Rows are methods. Columns are each subclass's F1, the fraction of its labeled cells called unknown, and the fraction of unlabeled cells predicted as that subclass that are called unknown, and each column has its own y axis label. `per_subclass/<subclass>.png` repeats `cutoff_tradeoff.png` for one subclass at a time.

`confidence_distribution/figures/confidence_ecdf.png` plots the empirical CDF of top-class probability (confidence) for labeled (green) and unlabeled (orange) cells, one panel per method and study, pooled over queries. The further the orange curve sits left of the green, the better a cutoff can separate them. The AUC in each panel is the chance that a random unlabeled cell has lower confidence than a random labeled cell (0.5 means indistinguishable). Pooled over studies, AUC is scvi_knn 0.72, scvi_rf 0.79, seurat 0.77. Per study it ranges from 0.51 to 0.93 (`confidence_distribution.tsv`).

`confidence_distribution/figures/confidence_roc.png` moves the cutoff from 0 to 1 over each cell's confidence (a cell is unknown when confidence is at or below the cutoff), pooled over studies, and plots the fraction of unlabeled cells called unknown (caught, y) against the fraction of labeled cells called unknown (lost, x). Dots mark cutoffs 0.25, 0.5 and 0.75, and the dotted diagonal is no separation. At cutoff 0.5 the methods call scvi_knn 23% of unlabeled and 9% of labeled, scvi_rf 91% of unlabeled and 47% of labeled, seurat 30% of unlabeled and 5% of labeled cells unknown (`confidence_roc.tsv`).
