#!/bin/bash
# Regenerate human-dependent producers and figures after the human Seurat whole_cortex ref_500 rerun (2026-11-06;
# fix_hs_seurat_ref500.sh, splice_hs_seurat_ref500.sh, evaluation_summary.nf human rerun). Mirrors
# regen_after_seurat50_fix.sh. Mouse-only producers (opc_precision_recall, microglia_precision_recall) and ref_100-only
# producers (absent_type_destinations, absent_type_assignments, note6) are unaffected.
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -euo pipefail
B=${REPO_ROOT}
ES=${WORKSPACE}/evaluation_summary.nf
PY="env PYTHONNOUSERSITE=1 ${CONDA_ENVS}/scanpyenv/bin/python"
U=$ES/combined_orgs/split_taxonomy/unknown_fraction
cp -a $U/unknown_fraction_counts.tsv.gz $U/unknown_fraction_counts.stale_hs_seurat_ref500_2026-11-06.tsv.gz
echo "=== unknown_fraction extract $(date -Is)"; (cd $ES && $PY bin/standalone/plot_unknown_fraction_cutoff.py extract && $PY bin/standalone/plot_unknown_fraction_cutoff.py plot)
echo "=== prep $(date -Is)"; (cd $B/fig3_celltype_f1/celltype_study_variance && $PY prep.py)
echo "=== extract_unknown $(date -Is)"; (cd $B/fig3_celltype_f1/celltype_study_variance && $PY extract_unknown.py)
echo "=== f1_vs_support $(date -Is)"; (cd $B/fig3_celltype_f1/f1_vs_support && $PY f1_vs_support.py)
echo "=== f1_vs_prevalence $(date -Is)"; (cd $B/fig3_celltype_f1/f1_vs_prevalence && $PY f1_vs_prevalence.py)
echo "=== vascular_immune_confusion $(date -Is)"; (cd $B/note06_references/vascular_immune_confusion && $PY vascular_immune_confusion.py)
echo "=== deep_nonit_mislabel $(date -Is)"; (cd $B/fig3_author_labels/deep_nonit_mislabel && $PY deep_nonit_mislabel.py)
echo "=== final_study_correlation $(date -Is)"; (cd $B/methods_query_selection/final_study_correlation && $PY final_study_correlation.py && $PY celltype_by_study.py)
echo "=== reference_coverage $(date -Is)"; (cd $B/note06_references/reference_coverage && $PY reference_coverage.py)
echo "=== study_level_values $(date -Is)"; (cd $B/qa/study_level_audit && $PY study_level_values.py && $PY build_audit.py)
echo "=== figures $(date -Is)"; bash ${MANUSCRIPT_DIR}/scripts/make_figures.sh fig1 fig2 fig3 figS3 figS5
echo "REGEN_DONE $(date -Is)"
