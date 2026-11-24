# unlabeled-cells

## Aim

We characterized the cells that authors left unannotated in the benchmark studies (human and mouse) and tested two ways to remove them: quality control (QC) filters and the classifiers' confidence threshold. The results feed Figure S4 and Supplementary Note 5 of the sc-manuscript.

## Layout

`qc_mask_overlap/` (formerly the mask-annotation-overlap repository) measured label coverage, the quality of unlabeled cells, their overlap with the sc-annotation QC mask, and QC floor sweeps. It also compared paper-reported with on-disk counts. `cutoff_eval/` (formerly unlabeled-cutoff-eval) scored unlabeled cells across confidence thresholds, computed ROC-optimal thresholds and drew Figure S4; it reads the unlabeled ratios and QC tables from `qc_mask_overlap/results/`. Each folder keeps its own Nextflow pipeline, README and results, and both histories were merged with their commits intact.

## Known issue

Percent mitochondrial counts in `qc_mask_overlap` used gene symbols starting with "MT"; Gemma names mitochondrial genes without that prefix, so those values count nuclear MT* genes (see `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/mito_gene_naming/`). `cutoff_eval/bin/qc_distribution.py` selects them by gene ID.

## Software environment

Create the conda env with `conda env create -f envs/scanpyenv.yml`.
