#!/bin/bash
# Stage 2 (score) of the mouse rerun, twice per reference size, from ONE stage 1 run (run_predict.sh):
#   score_nosplit: code and hierarchy of main 7f62bc6 (worktree annotation-benchmark-nosplit)
#   score_split:   branch split-glutamatergic-family (worktree annotation-benchmark-split). Its
#                  make_split_predict_dir.py first writes predict_split/ref_N (probabilities linked,
#                  ground truth rewritten) and refs_split/sub_N (ref_counts rewritten).
# Cutoffs 0 and 0.5. Resumable (-resume; the split dirs are built once). Run inside tmux bench_mm_score.
set -euo pipefail
NOSPLIT=/space/grp/rschwartz/rschwartz/annotation-benchmark-nosplit
SPLIT=/space/grp/rschwartz/rschwartz/annotation-benchmark-split
OUT=/cosmos/data/nextflow-eval-pipeline/results/annotation-benchmark-mm-probs-2026-10-28
CACHE=/cosmos/data/nextflow-eval-pipeline/results/cache/refs/census-map-fixes/mus_musculus/2024-07-01/brain/dataset_id
WORK=/cosmos/data/nextflow-eval-pipeline-work/annotation-benchmark-mm-probs-2026-10-28
LOGS=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/hippocampal_leakage_probs/logs
PY=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
sizes=${@:-100 50 500}
mkdir -p "$WORK/launch_score_nosplit" "$WORK/launch_score_split" "$LOGS"
for N in $sizes; do
  pred=$OUT/predict/ref_$N
  grep -q "Success     : true" "$LOGS/predict_ref_$N.log" || { echo "predict ref_$N not finished"; exit 1; }
  echo "=== score_nosplit ref_$N $(date -Is)"
  (cd "$WORK/launch_score_nosplit" && nextflow -log "$LOGS/score_nosplit_ref_$N.nextflow.log" run "$NOSPLIT/score/main.nf" \
      -profile conda -resume -process.executor slurm --cutoffs 0,0.5 --use_gap false \
      --predict_dir "$pred" --ref_dir "$CACHE/sub_$N/refs" \
      --relabel_r "$NOSPLIT/meta/census_map_mouse_author.tsv" --outdir "$OUT/score_nosplit/ref_$N") 2>&1 | tee "$LOGS/score_nosplit_ref_$N.log"
  if [ ! -e "$OUT/predict_split/ref_$N/.complete" ]; then
    rm -rf "$OUT/predict_split/ref_$N" "$OUT/refs_split/sub_$N"   # only partial output of this script
    $PY "$SPLIT/scripts/make_split_predict_dir.py" --predict_dir "$pred" --ref_dir "$CACHE/sub_$N/refs" \
        --out_predict_dir "$OUT/predict_split/ref_$N" --out_ref_dir "$OUT/refs_split/sub_$N" \
        2>&1 | grep -v Warning | tee "$LOGS/make_split_ref_$N.log"
    touch "$OUT/predict_split/ref_$N/.complete"
  fi
  echo "=== score_split ref_$N $(date -Is)"
  (cd "$WORK/launch_score_split" && nextflow -log "$LOGS/score_split_ref_$N.nextflow.log" run "$SPLIT/score/main.nf" \
      -profile conda -resume -process.executor slurm --cutoffs 0,0.5 --use_gap false \
      --predict_dir "$OUT/predict_split/ref_$N" --ref_dir "$OUT/refs_split/sub_$N" \
      --relabel_r "$SPLIT/meta/census_map_mouse_author.tsv" --outdir "$OUT/score_split/ref_$N") 2>&1 | tee "$LOGS/score_split_ref_$N.log"
  echo "=== done score ref_$N $(date -Is)"
done
echo ALL_SCORE_DONE
