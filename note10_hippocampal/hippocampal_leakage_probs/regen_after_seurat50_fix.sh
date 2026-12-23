#!/bin/bash
# Regenerate mouse-dependent producers and figures after the Seurat 50-cell rerun (2026-11-05).
# Producers that read only ref_100 (s5_calls, reference_coverage, absent_type_destinations) are unaffected.
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -euo pipefail
B=${REPO_ROOT}
ES=${WORKSPACE}/evaluation_summary.nf
PY="env PYTHONNOUSERSITE=1 ${CONDA_ENVS}/scanpyenv/bin/python"
U=$ES/combined_orgs/split_taxonomy/unknown_fraction
cp -a $U/unknown_fraction_counts.tsv.gz $U/unknown_fraction_counts.stale_seurat_ref50_2026-11-05.tsv.gz
echo "=== unknown_fraction extract $(date -Is)"; (cd $ES && $PY bin/standalone/plot_unknown_fraction_cutoff.py extract && $PY bin/standalone/plot_unknown_fraction_cutoff.py plot)
echo "=== prep $(date -Is)"; (cd $B/fig3_celltype_f1/celltype_study_variance && $PY prep.py)
echo "=== extract_unknown $(date -Is)"; (cd $B/fig3_celltype_f1/celltype_study_variance && $PY extract_unknown.py)
echo "=== f1_vs_support $(date -Is)"; (cd $B/fig3_celltype_f1/f1_vs_support && $PY f1_vs_support.py)
echo "=== opc $(date -Is)"; (cd $B/results_opc_confusion/opc_precision_recall && $PY opc_precision_recall.py)
echo "=== microglia $(date -Is)"; (cd $B/note06_references/absent_type_destinations && $PY microglia_precision_recall.py)
echo "=== f1_vs_prevalence $(date -Is)"; (cd $B/fig3_celltype_f1/f1_vs_prevalence && $PY f1_vs_prevalence.py)
echo "=== study_level_values $(date -Is)"; (cd $B/qa/study_level_audit && $PY study_level_values.py)
echo "=== figures $(date -Is)"; bash ${MANUSCRIPT_DIR}/scripts/make_figures.sh fig2 fig3 figS3
echo "REGEN_DONE $(date -Is)"
