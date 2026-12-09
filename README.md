# Benchmark post-hoc analyses

Each folder holds one analysis of the annotation benchmark results, with its script, outputs, figure and a manifest of input hashes.

- `psychencode_cohort_correlation/`: whether the eight PsychENCODE cohorts score more alike than other human query studies (per-label F1 and setting deviation profiles).
- `hippocampal_leakage/`: mouse cells from non-hippocampal tissue predicted as hippocampal types, and their QC (hemoglobin contamination). Used in Supplementary Note 4 of the manuscript.
- `final_study_correlation/`: the same correlations among the nine final human query studies (CMC as the only PsychENCODE cohort).
- `entorhinal_nomenclature/`: whether entorhinal excitatory neurons fit neocortical classes (Siletti whole-brain atlas, human); copied from unfiltered-nuclei-celltype-loss/docs.
- `seurat_persample_vs_study/`: superseded (see its README); do not use for the manuscript.
- `absent_type_destinations/`: where cells of author types missing from a reference were assigned, and their share of the receiving label (sc-manuscript Figure S6).
- `celltype_study_variance/`: per-cell-type F1 across studies and settings, variance decomposition and fraction labelled unknown (sc-manuscript Figures 3 and S3).
- `pipeline_modes_compute/`: sc-annotation-pipeline v2.2.0 (465552e), RF, kNN and Seurat in whole-study and per-sample mode on seven studies; runtime, memory and accuracy (in progress).

## Shared figure style and palette

`figstyle.py` holds the manuscript figure style. `manuscript_palette.tsv` (level, label, hex) is the one colour palette for every sc-manuscript figure; Python producers read it through `figstyle.PALETTE` or `figstyle.color()`, R producers with `read.delim(path, comment.char = "")`. We checked it with `palette_cvd_check.py` (colorspacious, /usr/bin/python3): the minimum pairwise CAM02-UCS delta-E within any figure's colour set under simulated deuteranopia, protanopia and tritanopia was 9.8 (`palette_cvd_check.json`).

## Software environment

Create the R env with `CONDA_CHANNEL_PRIORITY=strict conda env create -f envs/r-manuscript.yml` (conda-forge and bioconda only, R 4.3.3) or rebuild it exactly with `conda create -n r-manuscript --file envs/r-manuscript.lock.txt`; create the Python env with `conda env create -f envs/scanpyenv.yml`.

## Paths

We moved every absolute path out of the scripts into `config/paths.env` (WORKSPACE, MANUSCRIPT_DIR, NF_RESULTS, NF_WORK, CONDA_ENVS, and two inputs held outside the workspace). An environment variable with the same name overrides the file. Python scripts read it through `lib/bph_paths.py`, shell scripts through `config/load_paths.sh`, and the Nextflow configs read WORKSPACE from the environment. Paths inside this repository resolve from the repository root. The defaults point to the lab server locations as of December 2026. To run elsewhere, export the keys, for example `WORKSPACE=/data/repos MANUSCRIPT_DIR=/tmp/ms python plot_figures.py fig3`.

## Manuscript outputs, license and citation

These analyses produced Figures 3, S3, S5, S6, S7, S8 and S9; sc-manuscript `scripts/make_figures.sh` lists the script behind each. The scripts run with `$CONDA_ENVS/scanpyenv/bin/python`, so create the env from `envs/scanpyenv.yml` under that directory. The code is released under the Apache License 2.0 (`LICENSE`); cite it with `CITATION.cff`.

## Sample metadata not in git

Per-sample tables with sample attributes (`split_sample_composition.tsv`, `match_per_sample.tsv` under `unlabeled_cells/`) are not tracked. `unlabeled_cells/qc_mask_overlap/bin/split_composition.py` writes them from Gemma sample metadata; run it into DATA_ROOT before `compare_paper_counts.py`.
