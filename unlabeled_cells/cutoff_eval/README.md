# unlabeled-cutoff-eval

## Aim

We tested whether the classifiers' confidence threshold flags the cells that authors left unannotated without discarding labeled cells, in human and mouse. These analyses moved here from `mask-annotation-overlap` (`results/eval_cutoff/`, up to commit ea8a296), which also characterizes the unannotated cells.

## Inputs

Mouse: the `census-map-fixes_with_unlabeled_test` eval-pipeline runs (each sample's unlabeled cells added back at native ratio, 500 reference cells per type). `scripts/split_legacy_run0.py` rewrote the cutoff 0 run under the split glutamatergic family of annotation-benchmark main without re-predicting, and `nextflow_eval_pipeline/scripts/rebuild_cutoff_metrics.py` rescored it at every cutoff (`params.rebuilt_cutoffs`). Human: the annotation-benchmark stage 1 run `human_unlabeled_ratio_native`, restricted to the paper's query studies (`human_unlabeled_paper_studies`: GSE157827, GSE211870, GSE237718, Ling-2024; GSE180670 is a paper outlier). Ling-2024 has no author-unlabeled cells, so Figure S4 and the AUCs use three human studies, scored at cutoffs 0 and 0.25 with `score/` and rebuilt at every cutoff. The rebuild reproduced the real 0.25 run exactly (`.../human_unlabeled_paper_studies/gap_false/ref_500/cutoff_0/rebuilt_cutoffs/validation.tsv`).

## Run

`nextflow run main.nf -resume`. Commit `bin/` first so each `results/<organism>/<analysis>/manifest.json` records the code commit, then commit `results/`. `bin/fig_manuscript_unlabeled.py` draws sc-manuscript Figure S4 (`results/manuscript_figure/`); `--qc dots|bins|both` writes the draft QC options.

| Analysis | Script | Question |
|---|---|---|
| `cutoff_tradeoff/` | `cutoff_tradeoff.py` | How do labeled-cell F1 and the unknown rates change with the threshold? |
| `cutoff_tradeoff_by_celltype/` (mouse) | `cutoff_tradeoff_by_celltype.py` | The same per subclass |
| `confidence_distribution/` | `confidence_distribution.py` | Do unlabeled cells have lower confidence (AUC, ROC)? |
| `auc_vs_qc/` | `auc_vs_qc.py` | Does the per-study AUC follow the QC shift? |
| `unlabeled_fraction_vs_f1/` | `unlabeled_fraction_vs_f1.py` | Does a sample's F1 at threshold 0 follow its unlabeled fraction? |
| `unknown_by_qc_bin/` | `unknown_by_qc_bin.py` | Are unlabeled cells flagged more than labeled cells of the same UMI depth? |

## Results

Pooled AUC was 0.77, 0.75 and 0.71 in human and 0.79, 0.72 and 0.77 in mouse for scVI RF, scVI kNN and Seurat (`results/*/confidence_distribution/confidence_distribution.tsv`). At threshold 0.5, scVI RF called 39% of human and 91% of mouse unlabeled cells unknown, but also 10% and 47% of labeled cells, and its subclass macro F1 decreased from 0.92 to 0.86 (human) and from 0.80 to 0.55 (mouse) (`results/*/cutoff_tradeoff/cutoff_tradeoff.tsv`). Within study-wise UMI deciles the unknown-rate gap between unlabeled and labeled cells was close to the unbinned gap (`results/*/unknown_by_qc_bin/unknown_by_qc_bin_summary.tsv`), and the per-study AUC did not correlate significantly with the UMI shift (`auc_vs_qc_correlation.tsv`). Sample F1 decreased with the unlabeled fraction in mouse (Spearman rho -0.38 to -0.60) and increased with it in human (0.36 to 0.59) (`unlabeled_fraction_vs_f1_correlation.tsv`).

Rescoring mouse under the split taxonomy changed subclass F1 only in queries with coarse author labels ("Excitatory", now cortical or hippocampal glutamatergic) or Cajal-Retzius cells; mean subclass macro F1 at threshold 0 decreased by 0.016 (scVI kNN), 0.006 (scVI RF) and 0.004 (Seurat). Unknown rates did not change.
