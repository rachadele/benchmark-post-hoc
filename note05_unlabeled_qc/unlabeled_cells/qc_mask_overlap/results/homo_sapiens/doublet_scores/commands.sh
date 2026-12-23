#!/bin/bash
# Rerun Scrublet as QC_COUNTS did (same container, same mex inputs), then summarize. Run from qc_mask_overlap/.
set -euo pipefail
cd /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/qc_mask_overlap
IMG=/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev/.singularity_cache/raschwaa-scanpyenv-minimal-latest.img
SCR=/scratch/claude-30130/scrublet_scores_homo_sapiens; mkdir -p $SCR
export SINGULARITYENV_NUMBA_CACHE_DIR=$SCR/numba SINGULARITYENV_MPLCONFIGDIR=$SCR/mpl
export SINGULARITYENV_SC_PIPELINE_DIR=/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-mito-fix
export SINGULARITYENV_OMP_NUM_THREADS=8 SINGULARITYENV_NUMBA_NUM_THREADS=8 SINGULARITYENV_OPENBLAS_NUM_THREADS=8
singularity exec -B /space,/scratch $IMG python bin/scrublet_scores.py score --organism homo_sapiens
singularity exec -B /space,/scratch $IMG python bin/scrublet_scores.py summarize --organism homo_sapiens
