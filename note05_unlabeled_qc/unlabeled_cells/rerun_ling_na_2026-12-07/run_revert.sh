#!/bin/bash
set -euo pipefail
export PYTHONNOUSERSITE=1
echo "start $(date -Iseconds)"
cd /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/confidence_qc && /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/recombine_d.py
cd /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/confidence_qc && /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/confidence_qc.py
[ -f /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/unlabeled_cutoff_v4_ling_na.pre_revert.png ] || cp /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/unlabeled_cutoff_v4_ling_na.png /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/unlabeled_cutoff_v4_ling_na.pre_revert.png
cd /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval && /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/fig_s4_v4.py --mad_full --outdir /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure --png /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/unlabeled_cutoff_v4_ling_na.png
echo "REVERT_DONE $(date -Iseconds)"
