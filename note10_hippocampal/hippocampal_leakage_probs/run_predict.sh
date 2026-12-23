#!/bin/bash
# Stage 1 (predict) of the mouse benchmark rerun, run ONCE for both taxonomies.
# Predictions do not depend on the family split: references are subsampled per subclass
# (ref_keys[0]), probabilities are written per subclass, and queries are subsampled before
# relabelling. Only the ground-truth columns of obs.relabel.tsv depend on the taxonomy;
# make_split_predict_dir.py (branch split-glutamatergic-family) rewrites those for the split.
# Code: clean detached worktree at main 7f62bc6. Meta paths point at the main tree's meta/
# (tracked files unmodified there; author_cell_annotations moved there on 2026-10-26).
# Same settings as census-map-fixes; --git_branch census-map-fixes reuses the stored refs.
# Resumable: rerun this script (uses -resume). Run inside tmux bench_mm_predict.
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -euo pipefail
CODE=${WORKSPACE}/annotation-benchmark-nosplit
META=${WORKSPACE}/annotation-benchmark/meta
OUT=${NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28
LAUNCH=${NF_WORK}/annotation-benchmark-mm-probs-2026-10-28/launch_predict
LOGS=${REPO_ROOT}/note10_hippocampal/hippocampal_leakage_probs/logs
sizes=${@:-100 50 500}
mkdir -p "$LAUNCH" "$LOGS"
for N in $sizes; do
  pred=$OUT/predict/ref_$N
  echo "=== predict ref_$N $(date -Is) -> $pred"
  (cd "$LAUNCH" && nextflow -log "$LOGS/predict_ref_$N.nextflow.log" run "$CODE/predict/main.nf" \
      -params-file "$CODE/predict/params.mm.json" -profile conda -resume -process.executor slurm \
      --outdir "$pred" --subsample_ref "$N" --subsample_query 100 \
      --ref_split dataset_id --normalization_method SCT --subset_type sample --batch_correct true \
      --git_branch census-map-fixes \
      --relabel_q "$META/relabel_mus_musculus/*_relabel.tsv" \
      --relabel_r "$META/census_map_mouse_author.tsv" \
      --author_annotations_path "$META/author_cell_annotations/2024-07-01" \
      --original_celltype_columns "$META/author_cell_annotations/2024-07-01/original_celltype_columns.tsv") \
      2>&1 | tee "$LOGS/predict_ref_$N.log"
  echo "=== done predict ref_$N $(date -Is)"
done
echo ALL_PREDICT_DONE
