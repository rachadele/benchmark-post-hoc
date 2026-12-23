#!/bin/bash
# One study: QC_COUNTS flags (13 new studies only) then MAD_SWEEP --full_roc distances. Existing scripts, unchanged
# (rerun_ling_na copies), pipeline v2.2.0 qc_utils.py and gene lists, as sc-manuscript .../all_human/logs/run_*.sh.
s=$1
mkdir /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/mouse_qc_mad_cutoffs_20studies/logs/lock_$s 2>/dev/null || exit 0  # each study runs once
WS=/space/grp/rschwartz/rschwartz
D=$WS/benchmark-post-hoc/note05_unlabeled_qc/mouse_qc_mad_cutoffs_20studies
BIN=$WS/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/bin
IMG=$WS/sc-annotation-pipeline-rachel-dev/.singularity_cache/raschwaa-scanpyenv-minimal-latest.img
OLDG=$WS/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true
NEWG=$WS/get_gemma_data.nf/mouse_extra_studies_2026-12-17_author_true_process_samples_true
export SC_PIPELINE_DIR=$WS/sc-manuscript/documents/qc_audit/data_driven_thresholds/all_human/pipeline_v2.2.0
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6 NUMBA_NUM_THREADS=6
W=$D/logs/work_$s; mkdir -p $W; cd $W; export NUMBA_CACHE_DIR=$W/.numba_cache MPLCONFIGDIR=$W/.mpl
L=$D/logs/$s.log; echo "START $(date -Is)" > $L
if [ -d $OLDG/mex/$s ]; then
  G=$OLDG; Q=$WS/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/qc_mask_overlap/results/mus_musculus/qc_counts
else
  G=$NEWG; Q=$D/qc_counts
  singularity exec -B /space,/scratch $IMG python $BIN/qc_counts_local.py $s --gemma-dir $G --outdir $Q >> $L 2>&1 || { echo "FAILED qc_counts $(date -Is)" >> $L; exit 1; }
fi
/home/rschwartz/anaconda3/envs/scanpyenv/bin/python $BIN/mad_sweep.py --organism mus_musculus --gemma-dir $G --studies $s \
  --qc-counts $Q --outdir $D/mad_sweep_full/$s --full_roc >> $L 2>&1 || { echo "FAILED mad_sweep $(date -Is)" >> $L; exit 1; }
echo "DONE $(date -Is)" >> $L
