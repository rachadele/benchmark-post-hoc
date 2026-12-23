#!/usr/bin/env python3
"""Write sc-manuscript/documents/averaging_audit.tsv: one row per summary number in manuscript.md and supplement.md,
with its averaging unit and the study-level value read from study_level_values.tsv (this folder).
Locations are found by searching each quoted phrase in the current files.
Run: $CONDA_ENVS/scanpyenv/bin/python build_audit.py
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import MANUSCRIPT_DIR, WORKSPACE  # noqa: E402  (config/paths.env)
import hashlib
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
MS = Path(MANUSCRIPT_DIR)
SLV = HERE / "study_level_values.tsv"
SHA = hashlib.sha256(SLV.read_bytes()).hexdigest()
V = pd.read_csv(SLV, sep="\t").set_index("id")
B = WORKSPACE
SR_H = f"{B}/evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier_cmc_only/100/dataset_id/SCT/gap_false/aggregated_results/files/sample_results.tsv.gz"
SR_M = SR_H.replace("homo_sapiens_three_classifier_cmc_only", "mus_musculus_split_taxonomy")
LR_M = SR_M.replace("sample_results", "label_results")
EMM = f"{B}/evaluation_summary.nf/2024-07-01/*/100/dataset_id/SCT/gap_false/aggregated_models/*/files/*_emmeans_summary.tsv"
DE = f"{B}/psychENCODE-reanalysis/results_v2.1.2_limma/comparison/subclass/average_corr/combined/combined_filtered_corr.tsv"
UNL = f"{B}/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/cutoff_eval/results"
HP = f"{B}/benchmark-post-hoc/note10_hippocampal/hippocampal_leakage_probs"


def ms(i, sd=True):
    r = V.loc[i]
    return f"{r.study_level_mean:.2f} ± {r.study_level_sd:.2f}" if sd else f"{r.study_level_mean:.2f}"


def pct(i, sd=False):
    r = V.loc[i]
    return f"{r.study_level_mean:.0f}%" + (f" ± {r.study_level_sd:.0f}" if sd else "")


def rng(i, scale=1, fmt="{:.0f}%"):
    r = V.loc[i]
    return f"{fmt.format(r.range_lo * scale)} to {fmt.format(r.range_hi * scale)}"


S = "study_level_values.tsv"
# (file, phrase, current_value, current_unit, source_file, study_level_value, study_level_id, differs, note)
ROWS = [
 ("manuscript.md", "agreed closely with results from author labels (mean Spearman", "ρ = 0.83", "correlation, n/a", DE, "", "", "", "Mean over cell type x contrast pairs of a DE run on cohorts pooled into one model; no per-study unit."),
 ("manuscript.md", "achieved a mean macro F1 of 0.90 in human", "0.90", "per sample", SR_H, ms("human_deployed_subclass_macro_f1", False), "human_deployed_subclass_macro_f1", "yes", "Deployed setting, subclass. Per-sample mean 0.90 reproduced."),
 ("manuscript.md", "achieved a mean macro F1 of 0.90 in human and 0.79 in mouse", "0.79", "per sample", SR_M, ms("mouse_deployed_subclass_macro_f1", False), "mouse_deployed_subclass_macro_f1", "yes", "Deployed setting, subclass."),
 ("manuscript.md", "per-sample macro F1 averaged 0.89 ± 0.11", "0.89 ± 0.11", "per row [sample x setting]", SR_H, ms("human_subclass_macro_f1_all_configs_t0"), "human_subclass_macro_f1_all_configs_t0", "yes", "Human subclass, all configurations, threshold 0."),
 ("manuscript.md", "0.90 ± 0.09 at the class level", "0.90 ± 0.09", "per row [sample x setting]", SR_H, ms("human_class_macro_f1_all_configs_t0"), "human_class_macro_f1_all_configs_t0", "yes", ""),
 ("manuscript.md", "0.95 ± 0.09 at the family level", "0.95 ± 0.09", "per row [sample x setting]", SR_H, ms("human_family_macro_f1_all_configs_t0"), "human_family_macro_f1_all_configs_t0", "yes", ""),
 ("manuscript.md", "F1 scores ranged from 0.80 ± 0.13", "0.80 ± 0.13", "per row [sample x setting]", SR_M, ms("mouse_subclass_macro_f1_all_configs_t0"), "mouse_subclass_macro_f1_all_configs_t0", "yes", "Study-level mouse subclass F1 equals human (0.83); 'Performance was lower in mouse' no longer holds at subclass."),
 ("manuscript.md", "0.79 ± 0.14 and 0.85 ± 0.12", "0.79 ± 0.14", "per row [sample x setting]", SR_M, ms("mouse_class_macro_f1_all_configs_t0"), "mouse_class_macro_f1_all_configs_t0", "yes", ""),
 ("manuscript.md", "0.79 ± 0.14 and 0.85 ± 0.12", "0.85 ± 0.12", "per row [sample x setting]", SR_M, ms("mouse_family_macro_f1_all_configs_t0"), "mouse_family_macro_f1_all_configs_t0", "yes", ""),
 ("manuscript.md", "Precision exceeded recall at every level", "precision > recall", "per row [sample x setting]", SR_H, "holds", "human_*_macro_precision/recall_all_configs_t0", "no", "Holds at study level at all three levels in both species."),
 ("manuscript.md", "precision was 0.96 ± 0.06 and recall 0.89 ± 0.11", "0.96 ± 0.06", "per row [sample x setting]", SR_H, ms("human_subclass_macro_precision_all_configs_t0"), "human_subclass_macro_precision_all_configs_t0", "yes", ""),
 ("manuscript.md", "precision was 0.96 ± 0.06 and recall 0.89 ± 0.11", "0.89 ± 0.11", "per row [sample x setting]", SR_H, ms("human_subclass_macro_recall_all_configs_t0"), "human_subclass_macro_recall_all_configs_t0", "yes", ""),
 ("manuscript.md", "and 0.89 ± 0.09 and 0.81 ± 0.13 in mouse", "0.89 ± 0.09", "per row [sample x setting]", SR_M, ms("mouse_subclass_macro_precision_all_configs_t0"), "mouse_subclass_macro_precision_all_configs_t0", "yes", ""),
 ("manuscript.md", "and 0.89 ± 0.09 and 0.81 ± 0.13 in mouse", "0.81 ± 0.13", "per row [sample x setting]", SR_M, ms("mouse_subclass_macro_recall_all_configs_t0"), "mouse_subclass_macro_recall_all_configs_t0", "yes", ""),
 ("manuscript.md", "aggregated reference scored 4 F1 points below", "4 and 5 F1 points", "model", EMM, "", "", "", "Figure 2E reference x method emmeans (glmmTMB, study random intercept)."),
 ("manuscript.md", "Disease state, region match and treatment each changed F1 by <0.01", "<0.01", "model", EMM, "", "", "", "Covariate emmeans."),
 ("manuscript.md", "mean precision and recall of 0.95 and 0.56", "0.95, 0.56 (microglia); 0.03, 0.06 (macrophage)", "samples->studies", f"{B}/benchmark-post-hoc/note06_references/absent_type_destinations/microglia_precision_recall.tsv",
  f"{V.loc['mouse_microglia_precision_skip_all_classifiers_ref_sizes'].study_level_mean:.2f}, {V.loc['mouse_microglia_recall_all_classifiers_ref_sizes'].study_level_mean:.2f}; {V.loc['mouse_macrophage_precision_skip_all_classifiers_ref_sizes'].study_level_mean:.2f}, {V.loc['mouse_macrophage_recall_all_classifiers_ref_sizes'].study_level_mean:.2f}",
  "mouse_*_all_classifiers_ref_sizes", "no", "Already study-level (aggregated reference, all classifiers and sizes)."),
 ("manuscript.md", "with mean recall below 0.5 for the random forest and Seurat", "<0.5 (RF 0.42, Seurat 0.46), kNN 0.74", "per row [sample x setting]", LR_M,
  f"RF {ms('mouse_opc_recall_scvi_rf', False)}, Seurat {ms('mouse_opc_recall_seurat', False)}, kNN {ms('mouse_opc_recall_scvi_knn', False)}", "mouse_opc_recall_*", "yes", "References with OPCs (motor cortex atlas, aggregated), all sizes, threshold 0; six studies."),
 ("manuscript.md", "as for mouse macrophages (precision below 0.1)", "<0.1", "per row [sample x setting]", LR_M, ms("mouse_macrophage_precision_all", False), "mouse_macrophage_precision_all", "no", "Two studies with author macrophages; still below 0.1."),
 ("manuscript.md", "(Spearman ρ = 0.00), but more so in mouse (ρ = 0.32", "ρ = 0.00, 0.32", "correlation, n/a", f"{B}/benchmark-post-hoc/fig3_celltype_f1/f1_vs_support", "", "", "", "Correlation over sample x cell type points."),
 ("manuscript.md", "At threshold 0, 9% of predictions in non-hippocampal tissue", "9%", "pooled cells", f"{HP}/note7_recheck_summary.tsv", pct("hippo_pct_all"), "hippo_pct_all", "yes", "Four studies; per-study 0% (GSE199460.2, endothelial only) to 18% (GSE124952)."),
 ("manuscript.md", "This rate ranged from 0.5% to 1.2% for Seurat", "0.5% to 1.2%", "pooled cells", f"{HP}/note7_recheck_summary.tsv", rng("hippo_pct_seurat_range_refs", fmt="{:.1f}%"), "hippo_pct_seurat_range_refs", "yes", ""),
 ("manuscript.md", "and from 19% to 20% for kNN across references", "19% to 20%", "pooled cells", f"{HP}/note7_recheck_summary.tsv", rng("hippo_pct_scvi_knn_range_refs", fmt="{:.1f}%"), "hippo_pct_scvi_knn_range_refs", "yes", ""),
 ("manuscript.md", "averaged 0.83 ± 0.21 across cell types and contrasts", "0.83 ± 0.21, median 0.90, 0.69 ± 0.29, 0.78 ± 0.25", "correlation, n/a", DE, "", "", "", "DE pooled cohorts in one model. Supplementary Note 8 quotes the same quantity as 0.84 ± 0.19 (inconsistent with 0.83 ± 0.21)."),
 ("manuscript.md", "(ρ = 0.57, p = 0.002)", "ρ = 0.57, 0.37, 0.73", "correlation, n/a", f"{B}/psychENCODE-reanalysis/bin/de_agreement_vs_annotation.py", "", "", "", "Across 27 CMC author cell types."),
 ("manuscript.md", "correlated with a mean ρ of 0.49 on author labels", "0.49, 0.47", "correlation, n/a", DE, "", "", "", ""),
 ("manuscript.md", "mean per-sample subclass macro F1 was 0.90 ± 0.11", "0.90 ± 0.11", "per sample", SR_H, ms("human_deployed_subclass_macro_f1"), "human_deployed_subclass_macro_f1", "yes", ""),
 ("manuscript.md", "0.90 ± 0.11 in human and 0.79 ± 0.11 in mouse", "0.79 ± 0.11", "per sample", SR_M, ms("mouse_deployed_subclass_macro_f1"), "mouse_deployed_subclass_macro_f1", "yes", ""),
 ("manuscript.md", "kept median peak memory near 7 GB", "7 GB", "other: median over pipeline runs", f"{B}/benchmark-post-hoc/note07_08_compute_modes/pipeline_modes_compute", "", "", "", "Compute cost, not accuracy; study-level not applicable."),
 ("manuscript.md", "Seurat's pooled macro F1 for a study changed by at most 0.07", "0.07", "other: per study (maximum)", f"{B}/benchmark-post-hoc/archive/seurat_persample_vs_study", "", "", "no", "Already per study."),
 ("manuscript.md", "(one to four F1 points at the subclass level)", "1 to 4 F1 points", "model", EMM, "", "", "", "method emmeans, human subclass 0.830 to 0.866."),
 ("manuscript.md", "Descriptive averages are reported with their standard deviation (± SD) across samples", "SD across samples", "other: Methods statement of averaging unit", "", "SD across studies", "", "yes", "Statement changes with the unit."),
 ("supplement.md", "MetaNeighbor AUROC ≥ 0.99", "≥0.99, 0.96", "other: minimum over studies", f"{B}/cell-type-heterogeneity/metaneighbor-analysis/mouse/results/author_cell_type_with_ref/output/metaneighbor_aurocs.csv", "", "", "no", "Already per study."),
 ("supplement.md", "decreased by at most 0.13 between thresholds of 0 and 0.75", "0.13", "samples->studies", f"{B}/benchmark-post-hoc/fig3_celltype_f1/celltype_study_variance/celltype_heatmap.tsv", "", "", "no", "Already study-level (Figure 3); not recomputed."),
 ("supplement.md", "the random forest labelled 15% of human", "15%", "pooled cells", f"{B}/benchmark-post-hoc/fig3_celltype_f1/celltype_study_variance/unknown_by_celltype_counts.tsv.gz", f"{100 * V.loc['unknown_t0.5_Human_scvi_rf'].study_level_mean:.0f}%", "unknown_t0.5_Human_scvi_rf", "yes", "Threshold 0.5, all references and sizes."),
 ("supplement.md", "and 56% of mouse cells unknown", "56%", "pooled cells", f"{B}/benchmark-post-hoc/fig3_celltype_f1/celltype_study_variance/unknown_by_celltype_counts.tsv.gz", f"{100 * V.loc['unknown_t0.5_Mouse_scvi_rf'].study_level_mean:.0f}%", "unknown_t0.5_Mouse_scvi_rf", "yes", ""),
 ("supplement.md", "compared with at most 13% for kNN and Seurat", "13%", "pooled cells", f"{B}/benchmark-post-hoc/fig3_celltype_f1/celltype_study_variance/unknown_by_celltype_counts.tsv.gz",
  f"{100 * max(V.loc[i].study_level_mean for i in ['unknown_t0.5_Human_scvi_knn', 'unknown_t0.5_Human_seurat', 'unknown_t0.5_Mouse_scvi_knn', 'unknown_t0.5_Mouse_seurat']):.0f}%", "unknown_t0.5_*_scvi_knn/seurat", "yes", "Maximum is mouse kNN."),
 ("supplement.md", "(Spearman ρ = −0.09 and 0.04 in human", "ρ = −0.09, 0.04, 0.25, 0.31", "correlation, n/a", f"{B}/benchmark-post-hoc/fig3_celltype_f1/f1_vs_support", "", "", "", ""),
 ("supplement.md", "(pooled AUC 0.68 to 0.81", "0.68 to 0.81", "pooled cells", f"{UNL}/*/s4_restricted/auc.tsv", rng("unlabeled_auc_range", fmt="{:.2f}"), "unlabeled_auc_range", "yes", "Mean of per-study AUCs; Figure S4A labels pooled AUCs."),
 ("supplement.md", "flagged a median of 5% to 6% of unlabeled cells", "5% to 6%, <1%", "samples->studies", f"{B}/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/qc_mask_overlap/results/*/mad_sweep/mad_sweep.tsv", "", "", "no", "Median over studies (Figure S4B); not recomputed."),
 ("supplement.md", "varied among classifiers and studies, from 0.32 to 1.00", "0.32 to 1.00", "other: per study x classifier", f"{UNL}/manuscript_figure/optimal_threshold.tsv", rng("unlabeled_opt_threshold_range", fmt="{:.2f}"), "unlabeled_opt_threshold_range", "no", "Already per study."),
 ("supplement.md", "a median of 78% of unlabeled and 27% of labeled cells", "78%, 27%", "samples->studies", f"{UNL}/manuscript_figure/optimal_threshold.tsv",
  f"{pct('unlabeled_opt_median_unlabeled')}, {pct('unlabeled_opt_median_labeled')}", "unlabeled_opt_median_*", "no", "Median over study x classifier (cells pooled within study)."),
 ("supplement.md", "flagged 58% to 70% of unlabeled cells", "58% to 70%", "samples->studies", f"{B}/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/qc_mask_overlap/results/*/mad_sweep/mad_sweep.tsv", "", "", "no", "Median over studies; not recomputed."),
 ("supplement.md", "neural stem cells and pericytes (11% of query cells)", "11%", "pooled cells", f"{B}/benchmark-post-hoc/note06_references/reference_coverage/mouse_split_taxonomy/coverage.tsv", pct("mouse_missing_type_cells_pct"), "mouse_missing_type_cells_pct", "yes", "Per-study 0% to 19%."),
 ("supplement.md", "made up 45% to 59% of human VLMC calls", "45% to 59%", "pooled cells", f"{B}/benchmark-post-hoc/note06_references/reference_coverage/contamination_by_predicted_label.tsv", rng("human_vlmc_share_missing"), "human_vlmc_share_missing", "yes", "Per-study share pooled within study, mean over studies with >=10 VLMC calls (four studies); range over classifier x the seven references."),
 ("supplement.md", "OPCs made up 19% to 40% of mouse oligodendrocyte calls", "19% to 40%", "pooled cells", f"{B}/benchmark-post-hoc/note06_references/reference_coverage/mouse_split_taxonomy/contamination_by_predicted_label.tsv", rng("mouse_oligo_share_opc"), "mouse_oligo_share_opc", "yes", "Six studies."),
 ("supplement.md", "3,300 of 37,611 predictions (8.8%)", "8.8%", "pooled cells", f"{HP}/note7_recheck_summary.tsv", f"{V.loc['hippo_pct_all'].study_level_mean:.1f}%", "hippo_pct_all", "yes", "Counts (3,300 of 37,611) are pooled by definition."),
 ("supplement.md", ": 0.5 to 1.2% for Seurat", "0.5 to 1.2%", "pooled cells", f"{HP}/note7_recheck_summary.tsv", rng("hippo_pct_seurat_range_refs", fmt="{:.1f}%"), "hippo_pct_seurat_range_refs", "yes", ""),
 ("supplement.md", "3.9 to 10.2% for the scVI random forest", "3.9 to 10.2%", "pooled cells", f"{HP}/note7_recheck_summary.tsv", rng("hippo_pct_scvi_rf_range_refs", fmt="{:.1f}%"), "hippo_pct_scvi_rf_range_refs", "yes", ""),
 ("supplement.md", "18.9 to 19.8% for scVI kNN", "18.9 to 19.8%", "pooled cells", f"{HP}/note7_recheck_summary.tsv", rng("hippo_pct_scvi_knn_range_refs", fmt="{:.1f}%"), "hippo_pct_scvi_knn_range_refs", "yes", ""),
 ("supplement.md", "Most of these calls (72%) were made on excitatory neurons", "72%", "pooled cells", f"{HP}/note7_recheck_groups.tsv", "", "", "", "Composition of pooled calls, not a rate; study-level not meaningful (two of four studies have excitatory labels)."),
 ("supplement.md", "kNN called 61.7 to 68.2% of these neurons hippocampal", "61.7 to 68.2%", "pooled cells", f"{HP}/fig_s5_values.tsv", rng("hippo_knn_excitatory_ref_100", fmt="{:.1f}%"), "hippo_knn_excitatory_ref_100", "yes", "GSE124952 and GSE181021.2; samples with >=3 excitatory cells."),
 ("supplement.md", "this fraction was still 42.6 to 51.7%", "42.6 to 51.7%", "pooled cells", f"{HP}/fig_s5_values.tsv", rng("hippo_knn_excitatory_ref_500", fmt="{:.1f}%"), "hippo_knn_excitatory_ref_500", "yes", ""),
 ("supplement.md", "(0.40 vs. 0.46 for kNN in GSE124952", "0.40 vs. 0.46", "other: median over cells, one study", f"{HP}/s5_calls.tsv", "", "", "", "Single study; study-level not applicable."),
 ("supplement.md", "(Pearson r = −0.99)", "r = −0.99", "correlation, n/a", f"{B}/benchmark-post-hoc/note10_hippocampal/hippocampal_leakage_probs/leakage_vs_f1.tsv", "", "", "", "Points are study x setting already."),
 ("supplement.md", "(median 59% of counts)", "59%", "other: median over cells, one study", f"{HP}/qc_all_cells.tsv", "", "", "", "Single study."),
 ("supplement.md", "Mean Spearman ρ was 0.49 ± 0.16", "0.49 ± 0.16, 0.47 ± 0.15, 0.46 ± 0.15; 0.45 ± 0.18, 0.42 ± 0.17, 0.41 ± 0.17", "correlation, n/a", DE, "", "", "", "72 cell type x contrast pairs."),
 ("supplement.md", "(ρ = 0.84 ± 0.19 at the subclass level, main text)", "0.84 ± 0.19", "correlation, n/a", DE, "", "", "", "Does not match the main text value (0.83 ± 0.21)."),
 ("supplement.md", "with a median wall time of 0.22 h against 0.42 h", "0.22 h, 0.42 h, 1.4, 1.0 to 1.1, 3.0, 1.5 CPU h, slopes 0.90 to 0.95, 0.70", "other: median over pipeline runs", f"{B}/benchmark-post-hoc/note07_08_compute_modes/pipeline_modes_compute", "", "", "", "Compute cost; study-level not applicable."),
 ("supplement.md", "Per-sample runs had a median peak of 7.2 GB", "7.2, 26, 67 GB", "other: median/max over pipeline runs", f"{B}/benchmark-post-hoc/note07_08_compute_modes/pipeline_modes_compute", "", "", "", "Compute cost."),
 ("supplement.md", "Pooled macro F1 for a study differed by at most 0.07", "0.07; median −0.016 to 0.007; 0.02", "other: per study", f"{B}/benchmark-post-hoc/archive/seurat_persample_vs_study", "", "", "no", "Already per study."),
]

lines = {f: (MS / f).read_text().split("\n") for f in ["manuscript.md", "supplement.md"]}
out = []
for f, ph, cur, unit, src, slv, sid, diff, note in ROWS:
    hits = [i + 1 for i, l in enumerate(lines[f]) if ph in l and not l.startswith(">")]
    assert len(hits) == 1, (f, ph, hits)
    out.append(dict(location=f"{f}:{hits[0]}", quoted_phrase=ph, current_value=cur, current_unit=unit, source_file=src,
                    study_level_value=slv, study_level_source=f"{HERE / S} ({sid})" if sid else "",
                    study_level_sha256=SHA if sid else "", differs_after_rounding=diff, note=note))
pd.DataFrame(out).to_csv(MS / "documents/averaging_audit.tsv", sep="\t", index=False)
print(len(out), "rows")
