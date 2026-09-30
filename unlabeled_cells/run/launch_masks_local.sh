#!/usr/bin/env bash
# Runs sc-annotation-pipeline through PROCESS_QC for the six mouse studies lacking masks, from the local
# mex folders (production Gemma has no GSE247339.2). use_gemma false, so no Gemma access or credentials.
# The mask is per-sample MAD on QC metrics, so classifier choice does not change it.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
cd /space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev
nextflow run main.nf -profile test_mouse,singularity \
  --input "$HERE/samplesheet_six_local.csv" \
  --use_gemma false --upload_gemma false \
  -work-dir work/mask_overlap_six_local -resume
