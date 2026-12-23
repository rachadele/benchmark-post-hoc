#!/bin/bash
# Regenerates human_marker_check outputs and both MultiomeBrain heatmaps.
set -euo pipefail
PY="/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I"
HC=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note12_pipeline_gemma/human_marker_check; LM=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note12_pipeline_gemma/leukocyte_markers
git -C /space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev show origin/subclassmerged-default:assets/cell_type_markers.tsv | awk -F'\t' 'NR==1 || ($5=="homo_sapiens" && $6=="subclassmerged")' > $HC/current_markers_table.tsv
for c in MultiomeBrain CMC; do $PY $HC/label_stats.py $c; done
$PY $HC/evaluate.py MultiomeBrain CMC > $HC/evaluate.log
$PY $LM/marker_heatmap.py MultiomeBrain $HC/current_markers_table.tsv $LM/marker_heatmap_MultiomeBrain.png "current markers (subclassmerged-default)"
$PY $LM/marker_heatmap.py MultiomeBrain $HC/proposed_markers_table.tsv $LM/marker_heatmap_MultiomeBrain_proposed.png "proposed markers"
