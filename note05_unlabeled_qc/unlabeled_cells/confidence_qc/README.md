# confidence_qc

## Aim

We tested whether classifier confidence (top-class probability) follows the per-cell QC metrics of Supplementary Note 5 with and without author-unlabeled cells.

## Methods

Confidence came from the benchmark runs behind the manuscript figures (9 human, 7 mouse studies) and from the Note 5 runs with unlabeled cells at their native ratio (three human, seven mouse studies). The reference was whole_cortex with 500 cells per type at threshold 0 (`bin/sources.py`). `bin/cell_qc.py` computed log1p counts, log1p genes and percent mitochondrial counts (chrM genes by Ensembl ID) and the per-sample MAD distances of Note 5, using the rules of `qc_mask_overlap/bin/mad_sweep.py`. `bin/confidence_qc.py` computed Spearman rho per sample, over all cells and within types (subclasses with at least 50 cells, others pooled by family; unlabeled cells took their predicted type), then the median over samples per study and over studies per species.

## Results

For scVI RF, median rho over studies for UMI counts and detected genes lay between -0.07 and 0.11, except detected genes in mouse with unlabeled cells (0.23; `results/rho_summary.tsv`). Human cells with more mitochondrial counts had lower confidence (rho -0.46, four studies). Distance from the sample median also correlated negatively with confidence in human (combined MAD distance -0.28), so cells at either extreme had lower confidence. Mouse studies differed in sign; GSE185454 and GSE214244.1 were negative for counts and genes.

![confidence vs. QC](results/figures/confidence_qc_scvi_rf.png)

**Figure.** Spearman rho between scVI RF confidence and UMI counts (A), detected genes (B) and percent mitochondrial counts (C) per study. Markers are medians over samples and bars the interquartile range, for labeled cells (circles) and with unlabeled cells (triangles), all cells (filled) or within type (open).

## Caveats

Gemma matrices of CMC, GSE144136, GSE180928.1, Ling-2024 and Mathys-2023 had no chrM genes (`results/homo_sapiens/cell_qc/manifest.json`). GSE247339.1/.2 had only mt-Rnr1/2. Queries held 100 cells per sample, so within-type values were often missing.
