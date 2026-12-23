#!/bin/bash
# S4E refresh (2026-12-09): rho from the local confidence cache (bin/build_conf_cache.py), then Figure S4 and Note 5 numbers.
# Backups: confidence_qc/results_pre_s4e_2026-12-09, manuscript_figure_pre_s4e_2026-12-09, note5_old_vs_new_pre_s4e_2026-12-09.tsv
set -euo pipefail
N=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07
py=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
export PYTHONNOUSERSITE=1
MF=$N/cutoff_eval/results/manuscript_figure
echo "start s4e $(date -Iseconds)"
cd $N/confidence_qc && $py bin/confidence_qc.py --from_cache
cd $N/cutoff_eval && $py bin/fig_s4_v4.py --mad_full --outdir $MF --png $MF/unlabeled_cutoff_v4_ling_na.png
cd $N && $py -I note5_numbers.py
echo "S4E_DONE $(date -Iseconds)"
