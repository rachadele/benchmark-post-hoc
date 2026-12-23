#!/bin/bash
# Regenerates every output in mouse_marker_check (audit of current mouse markers; no proposals).
set -euo pipefail
PY="/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I"
D=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note12_pipeline_gemma/mouse_marker_check
git -C /space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev show origin/subclassmerged-default:assets/cell_type_markers.tsv | awk -F'\t' 'NR==1 || $5=="mus_musculus"' > $D/current_markers_table.tsv
$PY $D/label_stats.py > $D/label_stats.log 2>&1
$PY $D/evaluate.py > $D/evaluate.log 2>&1
$PY $D/marker_heatmap.py $D/current_markers_table.tsv $D/marker_heatmap_current.png "current markers (subclassmerged-default)" > $D/marker_heatmap.log 2>&1
$PY $D/make_manifest.py
