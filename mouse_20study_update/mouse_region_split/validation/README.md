# Validation of the region-split mouse benchmark

All checks passed except the two marked FAIL. Paths are in ../manifest.json.

| Check | Result | Source |
|---|---|---|
| 20 studies, 211 samples in predict, all sizes, methods and ten references | PASS, 6,330 of 6,330 per size | presence_predict_score.tsv |
| Same in score | PASS, 6,330 tasks completed per size; 0 of 7,416 files read were missing | ../hippocampal_confusion_missing_files.tsv |
| Query cells and truth labels identical to the previous run | PASS, 211 samples for each classifier and size | query_cells_vs_previous.tsv |
| Region per sample | 206 assigned (148 cortex, 58 hippocampus), five excluded, none guessed | sample_region_assignment.tsv, unassignable_samples.tsv |
| Each sample compared on its own region reference | PASS, asserted in ../compare_f1.py | ../f1_per_sample.tsv |
| References use author labels | PASS, all 121,149 reference cells have a mapped author label (0 without) | reference_label_source.tsv |
| Unmapped author labels | Meis2 only (152 source cells) | reference_unmapped_author_labels.tsv |
| Confusion tables use author-derived names | PASS, all labels are in the author map | confusion_labels_not_in_census_map.tsv |
| Reference cells per type | FAIL for some types, see below | reference_subclass_counts.tsv, reference_absent_or_tiny_types.tsv |
| Per-type draws reproduce the previous run | FAIL for capped types (0 of 251 identical); PASS for uncapped types (31 of 31) | reference_draw_overlap_vs_previous.tsv |
| Layout vs. baseline | Same, except six added reference folders and the score folder name (score_allcutoffs) | layout_diff_vs_baseline.tsv |

## Issues

1. The aggregated hippocampus reference has no OPC, pericyte, macrophage or neural stem cells, because these come only from the motor cortex atlas. The SMART-Seq v4 hippocampus reference has no endothelial, SMC, VLMC or Cajal-Retzius cells. score/ leaves such labels out of macro F1, which inflated it for hippocampal samples (../labels_not_scored_by_region_reference.tsv). Fix made: ../f1_common_labels.py compares only labels scored in all three branches. No fix to the references.
2. Small types were kept. Cortex references hold DG (one or two cells), SUB-ProS (15) and CA2-IG-FC (191). No fix.
3. Capped types were redrawn. Commit 4918778 changed the sampler, so this first build under per-type seeds cannot match the previous one. The new whole cortex reference is the control for region effects.
4. Code also differs from the previous run (7f62bc6 and c7422c6 to 4918778), so old vs. new unsplit mixes code and seed changes.
5. GSE199460.2 (five samples, "brain") was excluded from region-matched tables. GSE267545.1 used tissue and sample name because its region column is swapped (region_overrides.tsv). Both decisions were relayed by the mouse-extra-studies agent session.
6. `batch_keys` in params.yaml lists 22 studies at sizes 50 and 500 and 26 at size 100, because the saved list depends on timing. Every study used `sample_id`. No fix.
7. evaluation_summary.nf failed twice (an NFS race, then two empty stored files). We deleted the two empty files and resumed.
New files: assign_regions.py, validate_refs.py and validate_run.py (no existing script made these checks).
