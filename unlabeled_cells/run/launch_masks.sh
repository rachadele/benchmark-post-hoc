#!/usr/bin/env bash
# Runs sc-annotation-pipeline through PROCESS_QC for the six mouse studies lacking masks.
# Same settings as the GSE124952 run (ridiculous_volta): test_mouse profile, use_staging false,
# upload_gemma false. The mask is per-sample MAD on QC metrics, so classifier choice does not change it.
# Gemma credentials come from pre-set GEMMA_USERNAME / GEMMA_PASSWORD; never echoed.
set -euo pipefail
: "${GEMMA_USERNAME:?GEMMA_USERNAME not set}"
: "${GEMMA_PASSWORD:?GEMMA_PASSWORD not set}"
HERE=$(cd "$(dirname "$0")" && pwd)
cd /space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev
nextflow run main.nf -profile test_mouse,singularity \
  --input "$HERE/samplesheet_six.csv" \
  --use_staging false --upload_gemma false \
  -work-dir work/mask_overlap_six -resume
