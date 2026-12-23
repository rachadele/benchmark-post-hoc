#!/bin/bash
# Variant queries, one process per study (separate destination folders). tmux session upu_build.
set -uo pipefail
O=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_plus_unknown; G=/space/grp/rschwartz/rschwartz/get_gemma_data.nf
AB=/space/grp/rschwartz/rschwartz/annotation-benchmark
export PYTHONNOUSERSITE=1 TMPDIR=$O/nf/tmp OMP_NUM_THREADS=4; mkdir -p $TMPDIR $O/nf/queries
b() { /home/rschwartz/anaconda3/envs/scanpyenv/bin/python $O/bin/build_queries_plus_unknown.py --src $2 --dest $O/nf/queries/$1 --studies $1 --relabel_dir $3 > $O/logs/build_$1.log 2>&1; echo "$1 EXIT $?" >> $O/logs/build.status; }
rm -f $O/logs/build.status
b GSE144136 $G/all_homo_sapiens_samples $AB/meta/relabel_homo_sapiens &
b GSE180928.1 $G/all_homo_sapiens_samples $AB/meta/relabel_homo_sapiens &
b GSE247339.2 $G/study_names_mouse.txt_author_true_process_samples_true $AB/meta/relabel_mus_musculus &
wait; echo ALL_DONE >> $O/logs/build.status
