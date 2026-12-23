# Marker support for author and classifier labels in CMC disagreement cells

## Aim

All three classifiers disagreed with the author subclass more often in CMC cases than controls (`../cmc_case_f1`). We investigated whether marker expression in those cells supports the author label or the classifiers' label.

## Methods

We used the 100 scored cells per sample from `../cmc_case_f1/cells.parquet` (47 cases, 53 controls). Disagreement cells were defined two ways: v1, all three classifiers differed from the author label (classifier label = the label shared by at least two; scVI RF's label otherwise); v2, all three agreed on one label other than the author's.

Markers came from the whole-cortex Census 2024-07-01 ref_500 reference (SEA-AD and Allen neocortex; no CMC cells). After normalize_total (1e4) and log1p, one-vs-rest Wilcoxon tests (scanpy 1.10.4) gave the top 20 or 50 genes per label with log2 fold change > 1 and detection ≥ 0.25, for 19 subclasses plus deep layer non-IT and Vascular (`markers.tsv`). Pairwise markers (20 genes up in each label of an observed author-classifier pair) were a sensitivity set (`pairwise_markers.tsv`). Scores (`score_genes`) were computed per sample in the normalized Gemma CMC h5ads (`score.py`). A cell supported the classifiers when the classifier-label score exceeded the author-label score. Pairs without reference markers (16 v1 cells, mostly Immune called Microglia) were not scored.

Baselines used up to five agreeing cells (all three classifiers equal the author) of each type, from the same sample when present. Rates were averaged per sample, then over samples, and compared by Mann-Whitney U tests with Benjamini-Hochberg adjustment (`analyze.py`).

## Results

We found 220 v1 and 192 v2 cells (1.4 vs. 3.1 and 1.3 vs. 2.6 per 100 cells in controls vs. cases; `disagreement_counts.tsv`). Markers favoured the classifier label in 82% of v2 cells in both groups (adjusted p = 0.95; `classifier_support_tests.tsv`). This was close to agreeing cells of the classifier type (90% controls, 81% cases) and far from agreeing cells of the author type (17%, 21%). Other marker sets and v1 agreed (all adjusted p ≥ 0.94).

The most common pair, L2/3-6 IT called deep layer non-IT (45 cells), discriminated poorly. Deep-layer markers beat IT markers in 63% of agreeing IT cells (`by_pair_v2.tsv`). L6 CT called L6b favoured L6b in 44% of cells with one-vs-rest markers but in 97% with pairwise markers.

In agreeing cells, neither the author-label score nor its margin over the next label differed between groups for any type (minimum adjusted p = 0.75; `marker_shift_tests.tsv`).

## Conclusion

By markers, disagreement cells resembled the classifier type equally often in cases and controls. Marker expression in agreeing cells did not differ. This favours less reliable author labels in cases over altered expression. Markers came from the reference the classifiers were trained on, so agreement partly reflects a shared definition of each type.

## Figure

`cmc_case_f1_markers.png`: per-sample proportion of cells whose classifier-label markers scored higher (dots; bars are means), v2 subclass pairs, with (A) one-vs-rest and (B) pairwise markers. `run.sh` regenerates all outputs; `manifest.json` holds sha256 values and timestamps.
