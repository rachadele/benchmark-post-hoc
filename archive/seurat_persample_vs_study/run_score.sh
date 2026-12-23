#!/usr/bin/env bash
# Runs the benchmark's unmodified score/ pipeline on each adapted prediction dir (cutoffs 0 and 0.25, mouse defaults).
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
B=${REPO_ROOT}/archive/seurat_persample_vs_study/scoring
cd $B
for MODE in study_mode sample_mode; do
  nextflow -log $B/nf_$MODE.log run ${WORKSPACE}/annotation-benchmark/score/main.nf -profile conda \
    -work-dir $B/work_$MODE --predict_dir $B/predictions/$MODE/ref_100 --ref_dir $B/refs_sub100 \
    --cutoffs 0,0.25 --use_gap false > $B/log_$MODE.txt 2>&1
  echo "$MODE exit $?" >> $B/run_status.txt
done
echo done >> $B/run_status.txt
