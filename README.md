# Benchmark post-hoc analyses

This repository holds post-hoc analyses of the cell type annotation benchmark. Each folder contains one analysis with its script, small aggregate outputs, a figure and a manifest of input hashes. The annotation pipeline itself is a separate repository, PavlidisLab/sc-annotation-pipeline (Apache-2.0, release v2.2.0).

## Manuscript figures

We produced the following figures with the scripts below (run from the folder named; `$PY` is `$CONDA_ENVS/scanpyenv/bin/python`). sc-manuscript `scripts/make_figures.sh` records the exact calls and input hashes.

| Figure | Folder | Command |
|---|---|---|
| 3, S3 | `celltype_study_variance/` | `$PY plot_figures.py fig3`, `$PY plot_figures.py figS3` (S3 also uses `f1_vs_prevalence/f1_vs_prevalence.py`) |
| S4 | `unlabeled_cells/cutoff_eval/` | `$PY bin/fig_s4_v4.py --mad_full --tag v4` (manuscript version: `unlabeled_cells/rerun_ling_na_2026-12-07/`) |
| S5 | `note6_combined_figure/` | `$PY fig_note6_combined.py --ref_size 500` |
| S6 | `pipeline_modes_compute/` | `$PY compute_summary.py && $PY fig_compute_v4.py` |
| S7 | `pipeline_modes_compute/` | `$PY fig_modes_accuracy.py` |
| S8 | `condition_effects_per_study/` | `bash run.sh` |
| S9 | `hippocampal_leakage_probs/` | `$PY fig_s5_leakage.py` |
| S10 (null) | `de_permutation_null/` | `$PY de_permutation_null.py && $PY matched_effect_adjusted.py` (with `PSY_R`, `PSY_PADE`, `PSY_PIPE_TAG` set to the ten-cohort run) |

`figstyle.py` holds the shared figure style and `manuscript_palette.tsv` the colour palette used by every manuscript figure. Other folders hold supporting analyses cited in the Supplementary Notes; `seurat_persample_vs_study/` was superseded.

## Software environment

We created the Python environment with `conda env create -f envs/scanpyenv.yml` and the R environment with `CONDA_CHANNEL_PRIORITY=strict conda env create -f envs/r-manuscript.yml` (exact rebuild: `envs/r-manuscript.lock.txt`).

## Paths

The scripts read absolute locations from `config/paths.env` (WORKSPACE, MANUSCRIPT_DIR, NF_RESULTS, NF_WORK, CONDA_ENVS and two external inputs). An environment variable of the same name overrides the file. Python scripts read it through `lib/bph_paths.py` and shell scripts through `config/load_paths.sh`. The defaults point to the Pavlidis lab server as of December 2026. To run elsewhere, export the keys, for example `WORKSPACE=/data/repos MANUSCRIPT_DIR=/tmp/ms $PY plot_figures.py fig3`. Some older scripts still contain absolute paths and need editing before use elsewhere.

## Data not included

Sample metadata (per-sample disease, sex, age and other donor attributes) and per-sample or per-cell result tables are not in this repository or its history. Fetch the metadata following METADATA.md at METADATA.md in the Zenodo data record (https://doi.org/10.5281/zenodo.25254640), then rerun the upstream steps that write those tables. Large intermediate results are archived separately with the manuscript data.

## License and citation

The code is released under the MIT License (`LICENSE`). Cite it with `CITATION.cff`.

## Citation
Each GitHub release of this repository is archived on Zenodo with a DOI (see the Zenodo badge or search Zenodo for the repository name); cite the release you used and the manuscript "Large-scale reference-guided cell type re-annotation of single-cell brain data" (Schwartz, Poirier-Morency and Pavlidis). The tables behind the figures and the sample metadata are in the Zenodo data record https://doi.org/10.5281/zenodo.25254640.
