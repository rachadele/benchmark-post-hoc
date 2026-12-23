# Assignment of cell types missing from a reference

## Aim

We asked where query cells of an author subclass that a reference lacks were assigned, and what share of the receiving label's calls they made up (sc-manuscript Supplementary Note 6, Figure S6).

## Methods

`absent_type_destinations.py` read the subclass F1 tables (ref_100, cutoff 0) of the paper runs (human `homo_sapiens_three_classifier_cmc_only`, mouse `mus_musculus_split_taxonomy`). For every query holding an author type with ref_support 0, it read the per-cell predictions (6,579 human and 354 mouse files; 10,020 and 5,166 cells) and counted the predicted subclass of those cells (`destinations.tsv`). The counts reproduced the F1 table's support, and the top label of every row matched `../reference_coverage/absent_type_assignments.tsv`. The figure took the share of each label's calls from missing types from `../reference_coverage/contamination_by_predicted_label.tsv` (human) and `../reference_coverage/mouse_split_taxonomy/` (mouse). `--plot_only` redrew the figure. `manifest.json` holds input and output sha256 and the data version.

## Results

Most cells went to a related label (`destinations.tsv`). Pericytes and smooth muscle cells went mostly to VLMC on every human reference that lacked them except DFC, and made up 45% to 59% of VLMC calls on those seven references. Mouse OPCs went mostly to oligodendrocytes and made up 19% to 40% of oligodendrocyte calls on the two isocortex and hippocampus references.

![](fig_absent_type_destinations.png)

microglia_precision_recall.py computed mouse Microglia and Macrophage precision, recall and F1 with the aggregated reference (subclass, threshold 0; samples averaged within studies, then over studies) for the deployed setting and over all classifiers and reference sizes (microglia_precision_recall.tsv, manifest_microglia_pr.json).
