#!/bin/bash
# Rebuild the size-50 mouse references with branch region-matched-references (same inputs as the validated run:
# runs/mouse_region_split_20261218T1048 predict_ref_50; census map from mouse-extra-studies 4918778, author labels from main).
# Writes only into regression/refs_sub50. Run in tmux: region_matched_refs50.
set -euo pipefail
R=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/mouse_20study_update/region_matched_pipeline
AB=/space/grp/rschwartz/rschwartz/annotation-benchmark-region-matched-references
WS=/space/grp/rschwartz/rschwartz
PY=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
cd $R/regression/refs_sub50
srun --mem=72G -c 20 -C thrd64 --time=4:00:00 -J refs50_regression $PY $AB/predict/bin/get_census_adata.py \
  --organism mus_musculus --census_version 2024-07-01 --subsample_ref 50 \
  --relabel_path $R/regression/inputs/census_map_mouse_author_4918778.tsv --split_column dataset_id \
  --ref_collections "A taxonomy of transcriptomic cell types across the isocortex and hippocampal formation" \
                    "An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types" \
  --ref_keys subclass class family global --organ brain --seed 42 --region_split \
  --author_annotations_path $WS/annotation-benchmark/meta/author_cell_annotations/2024-07-01 \
  --original_celltype_columns $WS/annotation-benchmark/meta/author_cell_annotations/2024-07-01/original_celltype_columns.tsv
echo REFS50_DONE
