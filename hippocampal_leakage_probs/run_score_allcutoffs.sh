#!/bin/bash
# Stage 2 (score) of the mouse rerun with the split taxonomy at all eight paper cutoffs
# (0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.5, 0.75 = score/ defaults), sizes 50/100/500.
# Code: annotation-benchmark main after PR #2 (split merged). Inputs: predict_split/ref_N and
# refs_split/sub_N built by run_score.sh (make_split_predict_dir.py; same census map sha256 as main).
# Writes a NEW dir score_split_allcutoffs/ref_N (score_split/ is left untouched; cutoffs 0 and 0.5
# are rescored and diffed against it), then the per-cutoff params.yaml evaluation_summary.nf reads.
# Usage: run_score_allcutoffs.sh N   (one tmux session per N: bench_mm_score_all_N). Resumable (-resume).
set -euo pipefail
N=$1
CODE=/space/grp/rschwartz/rschwartz/annotation-benchmark
OUT=/cosmos/data/nextflow-eval-pipeline/results/annotation-benchmark-mm-probs-2026-10-28
WORK=/cosmos/data/nextflow-eval-pipeline-work/annotation-benchmark-mm-probs-2026-10-28/launch_score_split_allcutoffs_$N
LOGS=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/hippocampal_leakage_probs/logs
PY=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
D=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/hippocampal_leakage_probs
[ -e "$OUT/predict_split/ref_$N/.complete" ] || { echo "predict_split ref_$N missing"; exit 1; }
mkdir -p "$WORK" "$LOGS"
echo "=== score_split_allcutoffs ref_$N $(date -Is) code $(git -C $CODE rev-parse HEAD)"
(cd "$WORK" && nextflow -log "$LOGS/score_split_allcutoffs_ref_$N.nextflow.log" run "$CODE/score/main.nf" \
    -profile conda -resume -process.executor slurm --cutoffs 0,0.05,0.1,0.15,0.2,0.25,0.5,0.75 --use_gap false \
    --predict_dir "$OUT/predict_split/ref_$N" --ref_dir "$OUT/refs_split/sub_$N" \
    --relabel_r "$CODE/meta/census_map_mouse_author.tsv" --outdir "$OUT/score_split_allcutoffs/ref_$N") 2>&1 | tee "$LOGS/score_split_allcutoffs_ref_$N.log"
$PY "$D/make_eval_params.py" --predict_dir "$OUT/predict/ref_$N" --score_dir "$OUT/score_split_allcutoffs/ref_$N" | tee -a "$LOGS/score_split_allcutoffs_ref_$N.log"
echo "=== done ref_$N $(date -Is)"
echo SCORE_DONE_$N
