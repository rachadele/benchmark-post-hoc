# Vascular and immune confusion (human)

## Methods

`vascular_immune_confusion.py` read subclass label metrics at cutoff 0 from `homo_sapiens_three_classifier_cmc_only` label_results and the per-cell predictions of the knn-and-ma-et-al run that feeds it, keeping only references whose `ref_counts.tsv` contain the type. Per-cell author counts matched label_results support for every row. We report two settings: deployed (scVI RF, whole cortex, 500 cells per type) and pooled (all classifiers, references and sizes). Counts before subsampling were not on disk, so `ref_cells.tsv` gives lower bounds for types at the cap.

## Results

Pericytes, SMC and T cells occurred only in the dlPFC and whole cortex references (pericytes also in HMCAS, 32 cells). Author cells of each type numbered a median of one per sample (three for microglia, two for author Immune; `metrics.tsv`). In the deployed setting, 86-100% of vascular and immune errors stayed within the lineage (`lineage.tsv`): 51% of pericytes went to VLMC and 24% of microglia to other immune types. Pooled, 33% of endothelial and 94% of VLMC errors (VLMC: one study) left the lineage, spread over oligodendrocytes, L2/3-6 IT neurons and astrocytes. Predicted VLMC had the lowest purity, 49-63% (`purity.tsv`).
