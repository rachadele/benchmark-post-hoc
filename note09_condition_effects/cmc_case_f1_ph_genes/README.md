# Expression-based pH and agonal signatures and the CMC case F1 gap

## Aim

Recorded pH did not explain the lower macro F1 in CMC cases (`../cmc_case_f1_ph`). We tested whether an expression-based pH signature (1) differed between groups, (2) correlated with recorded pH and post-mortem interval (PMI), and (3) reduced the case coefficient when added to the F1 models.

## Methods

Counts came from Gemma's CMC author-cell-type pseudobulk (`/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results/author_submitted_true/class/experiment_pseudobulks/gemma/CMC/CMC_aggregated_gemma.tsv.gz`; 100 samples). Counts were summed per sample over all types, neuronal types and glia (astrocytes, oligodendrocytes, OPCs, microglia); pseudobulks under 100,000 counts were dropped (one neuronal, ten glial). Genes with ≥ 1 CPM in half the samples were log2(CPM + 1) transformed and z-scored across samples. Weights were `ph_lowph_w` (> 0 = higher at low pH) and `agonal_slow_w` (> 0 = higher with slow death) from `/space/grp/rschwartz/rschwartz/unfiltered-nuclei-celltype-loss/data/axes/axis_weights_pooled.tsv`. Genes were matched by exact symbol (Gemma stores it beside the NCBI ID; no symbol had two IDs). The signature was Σ w·z / Σ|w| (unit SD), over 11,538 pH and 11,326 agonal genes for all cells (`gene_sets.tsv`); a second version used the top 100 genes at each end, unweighted.

Neither axis used CMC or a schizophrenia contrast: the pH axis came from controls in ten non-CMC bulk dataset-regions and the agonal axis from GTEx.

F1 outcomes and the 88-sample set (plausible pH and PMI) matched `../cmc_case_f1_ph`. OLS models (HC3) were case, + PMI, + signature and + PMI + signature, also on the 94 samples with PMI and all 100. The eight prior unadjusted and PMI coefficients were reproduced. Power for recorded pH used a two-sample t test (α = 0.05).

## Results

The all-cell pH signature tracked recorded pH (Spearman ρ = -0.37, n = 89, p < 0.001; -0.39 in controls; Figure A), whereas the neuronal version did not (ρ = -0.09). It did not differ between groups (difference -0.06 SD, 95% CI -0.45 to 0.34) or correlate with PMI (ρ = -0.02). No signature differed between groups (`signature_tests.tsv`).

Adding any all-cell or neuronal signature changed the case coefficient by 3% or less; with PMI, 9-22% was removed, as with PMI alone (Figure B; `linear_models_signature.tsv`). The glial agonal signature predicted lower F1 for scVI RF and kNN (p ≤ 0.003) and removed 10-15% of the gap in 80 samples. Its top-gene version removed 2-4%; neither version differed between groups. It is exploratory given the number of models.

With 91 samples, recorded pH had 80% power to detect 0.20 pH units (d = 0.60); the observed CI (-0.16 to 0.12) excludes differences above 0.16 (`ph_power.tsv`).

## Conclusion

An expression-based pH proxy that tracks recorded pH did not differ between groups and did not explain the lower F1 in cases.

## Figure

`cmc_case_f1_ph_genes.png`. (A) All-cell pH signature against recorded pH; OLS line with 95% band. (B) Case coefficient on macro F1 (88-sample set) per adjustment; *glia rows use the 80 samples with a glial pseudobulk.

## Files

`run.sh` runs `analyze.py`, `fig.py` and `manifest.py` (sha256, timestamps). `per_sample_signature.tsv` holds donor values and is git-ignored.
