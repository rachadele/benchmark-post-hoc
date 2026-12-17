# Figure S6 caption notes

Written by fig_compute_v5.py; numbers come from pipeline_compute_v5_labels.tsv. This text was removed from the figure and belongs in the caption.

- Boxes show quartiles, whiskers show the range, and dots show one study each.
- Colour and the group headers give the classifier. Filled boxes show whole-study runs and open boxes show per-sample runs (panel F: filled dots whole study, open dots per sample).
- Gray dashed lines show the median of all runs in each mode, over all classifiers and reference sizes: B, 0.22 h per sample and 0.42 h whole study; C and F, 7.2 GB per sample and 16.4 GB whole study.
- Seurat needed more resources in the classification step than scVI RF. Median Seurat / median scVI RF ratio at 50, 100 and 500 reference cells per type: D (CPU hours), 21, 17, 13 per sample and 38, 55, 32 whole study; E (peak memory), 4, 4, 8 per sample and 10, 11, 10 whole study.
- Panel F shows one dot per study and mode: the median over that study's runs (three classifiers x three reference sizes). The labelled point is the largest whole-study median (PTSDBrainomics, 66.7 GB).
