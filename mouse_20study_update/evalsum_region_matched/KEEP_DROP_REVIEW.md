# evaluation_summary.nf keep/drop review (read-only): PASSED

## Methods

We listed `/space/grp/rschwartz/rschwartz/evaluation_summary.nf` to depth 3 and measured sizes with du in tmux (`du_sizes.txt` apparent, `du_bytes.txt` on disk). We searched git-tracked files in sc-manuscript, benchmark-post-hoc (BPH), celltype-differences, aim1-presentation, comp_exam and every other workspace repo. Nothing was deleted, moved or edited. All paths below sit under `/space/grp/rschwartz/rschwartz/evaluation_summary.nf/` unless they start with `/`.

## Results

The repository held 11.6 GB apparent (6.2 GB on disk). Every run's `params_added/` (~450 MB per human run) is read by BPH (absent_type_destinations, bootstrap_rank_summaries, final_study_correlation), so it stays.

| Item | Size (apparent) | Consumers | Verdict | Replacement |
|---|---|---|---|---|
| `2024-07-01/homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20` | 823M | Fig 3, S3, S8 (via BPH), cell counts | keep | |
| `2024-07-01/homo_sapiens_three_classifier_cmc_only` | 1.7G | Fig 1, Tables S1-S4, 10 BPH folders | keep | |
| `2024-07-01/{homo_sapiens,mus_musculus}_glmm_sample_re_2026-12-15` | 824M, 313M | Fig 2 models (`figures_inputs.tsv`), mouse cell counts | keep | |
| `2024-07-01/mus_musculus_split_taxonomy` | 628M | Fig 1, 3, S3, S5, S8, Tables S1-S4 | keep | |
| `2024-07-01/homo_sapiens_three_classifier` | 936M | BPH psychencode_cohort_correlation, glmm_refit; celltype-differences | keep (uncertain) | |
| `2024-07-01/mus_musculus_census_map_fixes` | 314M | celltype-differences, BPH reference_coverage, glmm_refit | keep (uncertain) | |
| `2024-07-01/mus_musculus_wmb_labels` | 390M | BPH bootstrap_rank_summaries/wmb_labels_2026-12-04 | keep (on hold) | |
| `2024-07-01/mus_musculus_l4rspaca_*`, `extra_studies_*` | 1.0G, 1K | mouse-extra-studies (active) | keep | |
| `2024-07-01/mus_musculus_census_map_fixes_treatment_fix` | 308M | BPH hippocampal_leakage_probs (old values) | superseded | split_taxonomy |
| `2024-07-01/mus_musculus_split_taxonomy_matched` | 310M | BPH hippocampal_leakage_probs (sensitivity) | unused | |
| `2024-07-01/mus_musculus_region_split_*_2026-12-18` | 2.5G | none (pre-fix, other-region rows, AUDIT D3) | superseded | `_region_matched_rule_full` (running) |
| `..._region_matched_rule` | 255K | none (killed run) | unused | |
| `..._region_matched_rule_test` | 466M | FIXES.md test evidence | superseded after full run | `_full` |
| `combined_orgs/split_taxonomy` | 28M | Fig 2 outdir (`make_figures.sh`), BPH | keep | |
| `combined_orgs/main_branch` | 5.3M | poster (`aim1-presentation/make_poster.py`) | keep (frozen) | |
| `combined_orgs/{cmc_only_treatment_fix,knn,split_taxonomy_matched,wmb_labels_preview}` | 13.6M | old Fig 2/3; none | superseded/unused | BPH celltype_study_variance |
| `post-hoc-figures/benchmarking_tables`, `celltype_precision_recall` | 1.5M | sc-manuscript symlinks only | unused (uncertain) | celltype-differences/glmm-precision-recall |
| `post-hoc-figures/census_map_fixes_comparison` | 448K | none | unused | |
| `bin/` add_params, aggregate_results, join_metadata, model_*.R, plot_combined_figures.R | | Fig 2 and all F1 tables | keep | |
| `bin/plot_config_ranking.py` | | BPH reference_coverage, bootstrap_rank_summaries (Note 6) | keep | |
| `bin/standalone/make_supplement_tables.py`, `plot_celltype_cutoff_heatmap.py` | | Tables S1-S4; imported by BPH plot_figures.py | keep | |
| `bin/standalone/plot_celltype_figure.R`, `plot_study_variance_combined.py`, `plot_unknown_fraction_cutoff.py` | | none current | superseded | BPH celltype_study_variance (plot_figures.py, extract_unknown.py) |
| `bin/standalone/plot_celltype_cutoff_figure.py`, `pull_benchmarking_tables.py` | | none | unused | |
| Steps CELLTYPE_METRICS, MODEL_ASSAY_EFFECTS, STUDY_VARIANCE, PLOT_CUTOFF | | only pull_benchmarking_tables | unused (uncertain) | BPH celltype_study_variance |

## Proposed deletions

The rows marked superseded or unused under `2024-07-01/`, `combined_orgs/` and `post-hoc-figures/` total 3.6 GB apparent (0.96 GB on disk). Of that, 2.97 GB depends on `_region_matched_rule_full` finishing. Rachel decides.

## Open questions

1. `make_figures.sh` fig2 still points at relabel/split_taxonomy models, whereas `figures_inputs.tsv` records glmm_sample_re. Which is current?
2. Do the Results cite the all-cohort human run (cohort filtering)?

## Manifest (sha256, first 16)

make_figures.sh 5a2c0a2c8e1d791e; figures_inputs.tsv 34dfe4a6a00fee97; figures_manifest.tsv 141c79a891ca8629; tables_inputs.tsv 5c4632a665f2cf3f; AUDIT.md 302ffb7b6e387038; FIXES.md dc60cb1eb6e2e6e0; du_bytes.txt 076d518488000ff3.
