# Benchmark post-hoc analyses

Each analysis folder holds one analysis of the annotation benchmark results, with its script, outputs, figure and a manifest of input hashes. On 2026-12-22 we grouped the folders under the manuscript item they feed; `MOVED.tsv` lists every old and new path. Manifests written before that date record the old paths. Folders that other repositories read have a relative symlink at their old path.

## Layout

| Folder | Feeds | Status |
|---|---|---|
| `fig2_glmm/` (glmm_refit) | Figure 2 | supporting |
| `fig3_celltype_f1/` (celltype_study_variance, f1_vs_support, f1_vs_prevalence) | Figure 3, Note 4, Figure S3 | producers |
| `fig3_author_labels/` (gse144136_labels, gse270951_low_f1, relabel_*, deep_nonit_mislabel) | Results and Discussion on author labels | supporting |
| `fig4_de_agreement/` (de_permutation_null) | Figure 4 null, read by psychENCODE-reanalysis | producer |
| `methods_query_selection/` (psychencode_cohort_correlation, final_study_correlation) | Methods, query datasets | supporting |
| `note02_taxonomy/` (entorhinal_nomenclature, taxonomy_hierarchy_no_global) | Note 2, Figure S2 | supporting |
| `results_de_merge_level/` (merge_rule, merge_rule_mouse) | Results, Gemma DE merge level | supporting |
| `note05_unlabeled_qc/` (unlabeled_cells, unlabeled_plus_unknown, mouse_qc_mad_cutoffs_20studies) | Note 5, Figure S4, Note 12 MAD defaults | producer |
| `note06_references/` (reference_coverage, absent_type_destinations, bootstrap_rank_summaries, note6_combined_figure, vascular_immune_confusion) | Note 6, Figure S5 | producers |
| `note07_08_compute_modes/` (pipeline_modes_compute) | Notes 7 and 8, Figures S6 and S7 | producer |
| `note09_condition_effects/` (condition_effects_per_study, condition_effects_all_configs, cmc_case_f1*) | Note 9, Figure S8; CMC case-control F1 investigation | producers; CMC folders exploratory |
| `note10_hippocampal/` (hippocampal_leakage_probs, knn_hippocampal_*) | Note 10, Figure S9 | producer |
| `note12_pipeline_gemma/` (marker checks, leukocyte_markers, naming audits, filtered-input detection) | Note 12; Results on the pipeline in Gemma | supporting |
| `results_opc_confusion/` (opc_*, hippo_opc_progenitor, npc_markers) | Results and Discussion on OPC recall | supporting |
| `mouse_20study_update/` | pending mouse 20-study rerun (Figures 1 to 3, S2, S3, S5, S8, S9) | in progress |
| `qa/` (study_level_audit) | preflight averaging audit | supporting |
| `archive/` (hippocampal_leakage, seurat_persample_vs_study, qc_annotation_survey) | superseded; Figure S1 now builds from the sc-manuscript copy | superseded |

## Shared figure style and palette

`figstyle.py` holds the manuscript figure style. `manuscript_palette.tsv` (level, label, hex) is the one colour palette for every sc-manuscript figure; Python producers read it through `figstyle`, R producers with `read.delim(path, comment.char = "")`. `palette_cvd_check.py` checked it for colour-vision deficiency (`palette_cvd_check.json`).

## Software environment and paths

Create the R env from `envs/r-manuscript.yml` (or exactly from `envs/r-manuscript.lock.txt`) and the Python env from `envs/scanpyenv.yml`. Absolute paths live in `config/paths.env`; an environment variable with the same name overrides the file. Python scripts read it through `lib/bph_paths.py`, shell scripts through `config/load_paths.sh`. Paths inside this repository resolve from the repository root, which every script finds by its own depth.

## Manuscript outputs, license and citation

sc-manuscript `scripts/make_figures.sh` lists the script behind each figure. The code is released under the Apache License 2.0 (`LICENSE`); cite it with `CITATION.cff`.

## Sample metadata not in git

Per-sample tables with sample attributes (`split_sample_composition.tsv`, `match_per_sample.tsv` under `note05_unlabeled_qc/unlabeled_cells/`) are not tracked. `note05_unlabeled_qc/unlabeled_cells/qc_mask_overlap/bin/split_composition.py` writes them from Gemma sample metadata; run it before `compare_paper_counts.py`.
