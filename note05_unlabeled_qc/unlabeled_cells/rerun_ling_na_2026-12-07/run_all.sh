#!/bin/bash
N=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07
bash $N/run_downstream.sh > $N/logs/run_downstream.log 2>&1 && /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I $N/make_comparison.py > $N/logs/make_comparison.log 2>&1
echo "ALL_EXIT $?" >> $N/logs/make_comparison.log
