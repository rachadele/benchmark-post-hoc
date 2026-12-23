#!/bin/bash
# Rerun mouse Seurat at 50 reference cells per type after a stale-cache bug (found 2026-11-05).
# The Seurat reference storeDir cache refs_seurat/census-map-fixes/mus_musculus/.../sub_50 held .rds files
# built 2026-09-23 from an older census map: whole_cortex and the motor cortex atlas had no OPC label, and
# both Allen taxonomy references labelled microglia "Macrophage". sub_100 and sub_500, the scVI references
# and the human caches were correct. Approved by Rachel 2026-11-05.
# Steps: back up stale files (nothing deleted), rebuild the four sub_50 Seurat references, rerun predict
# ref_50 (scVI cached), split, score (all cutoffs), then evaluation_summary.nf mouse split run (-resume).
# Run inside tmux seurat50_fix. Resumable: each step uses -resume; backups are skipped if present.
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -euo pipefail
D=${REPO_ROOT}/note10_hippocampal/hippocampal_leakage_probs
O=${NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28
C=${NF_RESULTS}/cache/refs_seurat/census-map-fixes/mus_musculus/2024-07-01/brain/dataset_id/sub_50/SCT/dims_50/feat_2000/batch_true
ES=${WORKSPACE}/evaluation_summary.nf/2024-07-01/mus_musculus_split_taxonomy
B=$O/stale_seurat_ref50_2026-11-05
source ${CONDA_ENVS}/../etc/profile.d/conda.sh; conda activate scanpyenv

if [ ! -e "$B/.backup_done" ]; then
  echo "=== backup $(date -Is)"
  mkdir -p "$B/refs_seurat_cache_sub_50" "$B/score_split_allcutoffs" "$B/score_split" "$B/score_nosplit" "$B/logs"
  sha256sum "$C"/*.rds > "$B/refs_seurat_cache_sub_50/sha256.txt"
  mv "$C"/*.rds "$B/refs_seurat_cache_sub_50/"
  cp -a "$O/predict/ref_50/predictions/seurat" "$B/predict_ref_50_seurat"
  mv "$O/predict_split/ref_50" "$B/predict_split_ref_50"
  mv "$O/refs_split/sub_50" "$B/refs_split_sub_50"
  for s in score_split_allcutoffs score_split score_nosplit; do
    for c in "$O/$s/ref_50"/cutoff_*; do mkdir -p "$B/$s/$(basename $c)"; cp -a "$c/seurat" "$B/$s/$(basename $c)/"; done
  done
  cp -a "$ES/100/dataset_id/SCT/gap_false" "$B/evaluation_summary_gap_false"
  cp -a "$D/logs/predict_ref_50.log" "$D/logs/score_split_allcutoffs_ref_50.log" "$B/logs/" 2>/dev/null || true
  touch "$B/.backup_done"
fi

echo "=== predict ref_50 $(date -Is)"
bash "$D/run_predict.sh" 50
echo "=== split + score (0, 0.5) ref_50 $(date -Is)"
bash "$D/run_score.sh" 50
echo "=== score all cutoffs ref_50 $(date -Is)"
bash "$D/run_score_allcutoffs.sh" 50
echo "=== evaluation summary $(date -Is)"
bash "$ES/run.sh"
echo "SEURAT50_FIX_DONE $(date -Is)"
