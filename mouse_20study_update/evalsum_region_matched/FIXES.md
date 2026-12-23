# Fixes for the evaluation_summary.nf region-split audit

We fixed audit defects D1 to D9 on branches `region-matched-references` of evaluation_summary.nf (3c0c1ea0 to b615c66d) and annotation-benchmark (416e890 to f1e283e). Nothing was pushed.

## Tests

We reran the audit tests on the same ref_50, cutoff 0 subset, then ran the workflow on ref_50 with eight cutoffs (16 tasks, exit 0). Test files are in `/space/grp/rschwartz/rschwartz/benchmark-tracking/unattended/runs/evalsum_region_fix_20261219T1509/test`. The run is in `/space/grp/rschwartz/rschwartz/evaluation_summary.nf/2024-07-01/mus_musculus_region_split_refs_20studies_cap100_2026-12-18_region_matched_rule_test`.

| Defect | Fix | Commit | Test |
|---|---|---|---|
| D1 | Score already wrote the table (075863d) and now stops on a sample without a row. The workflow stops on split references without a table | f1e283e, 9f6a201d | `score_test.log`, `run_guard.log`: both guards exit 1 |
| D2 | Missing samples raise an error | 9f6a201d | `agg_missing/log` |
| D3 | Only deployed and baseline rows of assigned samples are kept | 9f6a201d | `check_agg.out`: 0 MOp rows on hippocampal samples (696 before) |
| D4 | Deployed rows only; `sample_region` and `reference:sample_region`; emmeans by region; separate baseline model | 79e1d3ba | `check_run_steps.out`: no non-estimable mean |
| D5 | Ranking uses deployed references, with per-region rankings | 71289072 | 19 of 19 studies (1 of 20 before) |
| D6 | Five steps use deployed rows | 71289072 | `check_run_steps.out`: 0 raw region references |
| D7 | Role filter; studies without a suspension type are listed | 79e1d3ba | `assay_model_studies.tsv` |
| D8 | `--hs_subsample_ref`, `--mm_subsample_ref`; "region matched" labels; raw boxes on deployed rows | b615c66d | `figures/region_matched_test_panel_D_reference_mouse.png` |
| D9 | `region_match` equals the deployed role; `sample_region` added to the study table | 9f6a201d | `check_agg.out` |
| New | `contamination.tsv` held 12,141 rows of the other region; it now follows the rule | 9f6a201d | `check_run_contam.out`: 0 |

## Second pass

We reread every audited file. `make_supplement_tables.py` does not group by reference (verdict OK). A human run gave an identical config ranking. All figures were readable.

Remaining issues: (1) GSE199460.2 has no region and is absent from every output, leaving 19 of 20 studies; (2) the assay model used 6 of 19 studies because 13 lack a suspension type in `assets/study_metadata_mus_musculus.tsv` (metadata gap); (3) MOp has cortex samples only and is left out of the all-study ranking; (4) the standalone "whole cortex" scripts still plot the unsplit baseline; (5) the existing scores (4918778) have no assignment table, so the full run needs `--region_assignment`.
