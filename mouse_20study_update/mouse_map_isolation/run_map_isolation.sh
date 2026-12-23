#!/bin/bash
# Rescore the OLD mouse predictions (annotation-benchmark-mm-probs-2026-10-28, ref_500, 7 studies) twice with the real
# pipeline: make_split_predict_dir.py (applies relabel_q + relabel_r to stage 1 output, no re-prediction), then score/main.nf
# at cutoff 0, use_gap false. A = old meta (7f62bc6), B = new meta (e18b729). Resumable; never overwrites.
set -euo pipefail
W=/space/grp/rschwartz/rschwartz/benchmark-tracking/unattended/runs/mouse_map_isolation_20261218T1034
AB=/space/grp/rschwartz/rschwartz/annotation-benchmark
PY=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
OLDRUN=/cosmos/data/nextflow-eval-pipeline/results/annotation-benchmark-mm-probs-2026-10-28
PRED=$OLDRUN/predict/ref_500
REFS=/cosmos/data/nextflow-eval-pipeline/results/cache/refs/census-map-fixes/mus_musculus/2024-07-01/brain/dataset_id/sub_500/refs
L=$W/logs
run_lane() {  # $1 name, $2 meta dir
  NAME=$1; META=$2
  OUT=/cosmos/data/nextflow-eval-pipeline/results/$NAME
  WORK=/cosmos/data/nextflow-eval-pipeline-work/$NAME
  if [ ! -e $OUT/predict_split/ref_500/.complete ]; then
    [ -e $OUT/predict_split/ref_500 ] && { echo "partial $OUT/predict_split/ref_500 exists, remove by hand"; exit 1; }
    mkdir -p $OUT/predict_split $OUT/refs_split
    $PY $AB/scripts/make_split_predict_dir.py --predict_dir $PRED --ref_dir $REFS \
      --out_predict_dir $OUT/predict_split/ref_500 --out_ref_dir $OUT/refs_split/sub_500 \
      --relabel_q_dir $META/relabel_mus_musculus --mapping_file $META/census_map_mouse_author.tsv > $L/make_split_$NAME.log 2>&1
    touch $OUT/predict_split/ref_500/.complete
  fi
  if ! grep -q "Scoring finished" $L/score_$NAME.log 2>/dev/null; then
    (cd $AB/score && nextflow -log $L/score_$NAME.nextflow.log run main.nf -profile conda -resume -process.executor slurm -ansi-log false \
      -w $WORK/work_score --cutoffs 0 --use_gap false --predict_dir $OUT/predict_split/ref_500 --ref_dir $OUT/refs_split/sub_500 \
      --relabel_r $META/census_map_mouse_author.tsv --outdir $OUT/score/ref_500) > $L/score_$NAME.log 2>&1
  fi
  grep -q "Scoring finished" $L/score_$NAME.log && echo "LANE_OK $NAME $(date -Is)"
}
run_lane map_isolation_old_map_7f62bc6_2026-12-18 $W/meta_7f62bc6
run_lane map_isolation_new_map_e18b729_2026-12-18 /space/grp/rschwartz/rschwartz/benchmark-tracking/unattended/runs/mouse_rebuild_refs_and_rerun_20261217T1947/meta_e18b729/meta
echo CHAIN_DONE $(date -Is)
