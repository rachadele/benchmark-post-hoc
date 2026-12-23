#!/bin/bash
# Finish of run_normmax.sh without confidence_qc.py (stopped on Rachel's instruction via manuscript-server, 2026-12-09:
# no prediction-table reads). Panel E of Figure S4 still shows the raw-max d_combined rho (stale).
set -euo pipefail
N=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07
py=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
export PYTHONNOUSERSITE=1
MF=$N/cutoff_eval/results/manuscript_figure
echo "start finish $(date -Iseconds)"
cd $N/cutoff_eval && $py bin/fig_s4_v4.py --mad_full --outdir $MF --png $MF/unlabeled_cutoff_v4_ling_na.png
cd $N && $py -I note5_numbers.py
echo "NORMMAX_FINISH_DONE $(date -Iseconds)"
