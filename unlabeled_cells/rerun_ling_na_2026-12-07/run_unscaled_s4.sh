#!/bin/bash
# Figure S4 with the unscaled combined MAD filter (Rachel, 2026-12-17): combined = plain max of the four distances, one
# common k. Panel B reads the sweep kept before the 2026-12-09 normalisation (mad_sweep_full_pre_normmax_2026-12-09);
# panel E reads rho recomputed with d_combined = max(d_umi, d_genes, d_mito, d_resid) into a new folder. B marks the
# pipeline default mask as its own point. Data (cell tables, confidence cache) stay in the local rerun folder L.
set -euo pipefail
L=${L:-/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07}
N=$(cd "$(dirname "$0")" && pwd)
OUT=${OUT:-/space/grp/rschwartz/rschwartz/release_prep/bph_s4_nine_human/s4_out}
# nine-study human configuration (Rachel, 2026-12-18); HUMAN_SUMMARY= (empty) keeps the human rows of MASK_SUMMARY
HUMAN_SUMMARY=${HUMAN_SUMMARY-/space/grp/rschwartz/rschwartz/sc-manuscript/documents/qc_audit/data_driven_thresholds/all_human/results/full_mask_summary.tsv}
# proposed QC mask for the B inset and per-metric circles (Rachel, 2026-12-18); MASK_SUMMARY= (empty) restores the old 5/5/5/20 mask
MASK_SUMMARY=${MASK_SUMMARY-/space/grp/rschwartz/rschwartz/sc-manuscript/documents/qc_audit/data_driven_thresholds/checks/results/full_mask_summary.tsv}
py=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
export PYTHONNOUSERSITE=1
cd $N/confidence_qc && $py bin/confidence_qc.py --from_cache --combined unscaled --results_in $L/confidence_qc/results \
  --outdir $N/confidence_qc/results_unscaled_2026-12-17
cd $N/cutoff_eval && S4_DATA_DIR=$L $py bin/fig_s4_v4.py --mad_full --mad_dir mad_sweep_full_pre_normmax_2026-12-09 \
  --rho_root $N/confidence_qc/results_unscaled_2026-12-17 --outdir $OUT --png $OUT/unlabeled_cutoff.png ${MASK_SUMMARY:+--mask_summary $MASK_SUMMARY} ${HUMAN_SUMMARY:+--human_summary $HUMAN_SUMMARY}
