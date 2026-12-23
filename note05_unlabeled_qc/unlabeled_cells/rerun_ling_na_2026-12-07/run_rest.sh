#!/bin/bash
# Downstream Figure S4 / Note 5 producers on the Ling-2024 NA rerun. Copies of the unlabeled-cells scripts (bin/ in each
# subfolder) with input paths pointed at the new run; originals untouched. Run in tmux session ling_na_rest (steps after Nextflow; s4 and optimal_threshold use bin/fastlist.py).
set -euo pipefail
N=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07
py=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
export PYTHONNOUSERSITE=1
MF=$N/cutoff_eval/results/manuscript_figure; mkdir -p $MF
echo "start rest $(date -Iseconds)"
cd $N/cutoff_eval && $py bin/s4_restricted_curves.py --organism homo_sapiens
cd $N/cutoff_eval && $py bin/metrics_by_threshold.py --organism homo_sapiens
cd $N/cutoff_eval && $py bin/optimal_threshold.py --outdir $MF --png $MF/optimal_threshold.png
cd $N/qc_mask_overlap && $py bin/mad_optimal_k.py
cd $N/qc_mask_overlap && $py bin/doublet_fractions.py --organism homo_sapiens
cd $N/confidence_qc && $py bin/cell_qc.py --organism homo_sapiens --workers 4
cd $N/confidence_qc && $py bin/confidence_qc.py
cd $N/cutoff_eval && $py bin/fig_s4_v4.py --mad_full --outdir $MF --png $MF/unlabeled_cutoff_v4_ling_na.png
cd $N && $py -I note5_numbers.py
echo "DOWNSTREAM_DONE $(date -Iseconds)"
$py -I /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/make_comparison.py > /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/logs/make_comparison.log 2>&1
echo "ALL_DONE $(date -Iseconds)"
