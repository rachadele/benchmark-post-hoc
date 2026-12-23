#!/bin/bash
# Finish after run_rest2.sh: fig_s4_v4 needs auc_vs_delta_f1.tsv, which fig_manuscript_unlabeled.py writes only with --qc v2.
set -euo pipefail
N=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07
py=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
export PYTHONNOUSERSITE=1
MF=$N/cutoff_eval/results/manuscript_figure
echo "start rest3 $(date -Iseconds)"
cd $N/cutoff_eval && $py bin/fig_manuscript_unlabeled.py --qc v2 --outdir $MF --png $MF/fig_unlabeled_cutoff_v2.png
cd $N/cutoff_eval && $py bin/fig_s4_v4.py --mad_full --outdir $MF --png $MF/unlabeled_cutoff_v4_ling_na.png
cd $N && $py -I note5_numbers.py
echo "DOWNSTREAM_DONE $(date -Iseconds)"
$py -I $N/make_comparison.py > $N/logs/make_comparison.log 2>&1
echo "ALL_DONE $(date -Iseconds)"
