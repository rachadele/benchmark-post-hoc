#!/bin/bash
# Scrublet doublet scores for the two human studies that enter the unlabeled group (unchanged scrublet_scores.py, same
# container and pipeline v2.2.0 checkout as all_human/logs/run_qc_counts.sh). tmux session upu_scrublet.
O=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_plus_unknown
D=/space/grp/rschwartz/rschwartz/sc-manuscript/documents/qc_audit/data_driven_thresholds/all_human
IMG=/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev/.singularity_cache/raschwaa-scanpyenv-minimal-latest.img
rm -f $O/logs/scrublet.status
for s in GSE144136 GSE180928.1; do
 ( W=$O/nf/scrublet_work_$s; mkdir -p $W; cd $W; export NUMBA_CACHE_DIR=$W/.numba MPLCONFIGDIR=$W/.mpl SC_PIPELINE_DIR=$D/pipeline_v2.2.0 OMP_NUM_THREADS=8 PYTHONDONTWRITEBYTECODE=1
   singularity exec -B /space,/scratch $IMG python $O/scrublet/bin/scrublet_scores.py score $s --organism homo_sapiens > $O/logs/scrublet_$s.log 2>&1; echo "$s EXIT $?" >> $O/logs/scrublet.status ) &
done; wait; echo ALL_DONE >> $O/logs/scrublet.status
