# Below-median merge rule

## Methods

`below_median_merge.py` read the cached per-sample counts (whole cortex reference, scVI RF, 500 cells per type, cutoff 0) and reused the `f1_cutoff` code. For F1, precision and recall we averaged per sample, per study, then across studies. The reference value was the median over types with author cells (`medians.tsv`). We took 95% intervals from 2000 bootstrap resamples (seed 1) of studies, then samples; one-study types resampled samples only (`one_study`). A label was below typical when its upper bound fell under the median. It merged with the same-family label its cells were most often called, as in `f1_cutoff`, and we repeated with the median held at its unmerged value. Each metric drove its own merges. We also tested the 25th percentile.

## Results

Point values matched `f1_cutoff_steps.tsv` (39 checks, `manifest.json`). Medians were human F1 0.88, precision 0.98, recall 0.88, and mouse 0.68, 0.98, 0.68. By F1, human merged Pericyte + VLMC and LAMP5 + PAX6 + SNCG, and Microglia had no partner. Mouse merged Macrophage + Microglia, and Cajal-Retzius had no partner. Recall also merged mouse CA1-ProS + CA3. Results: `below_median_types.tsv`, `below_median_steps.tsv`.
