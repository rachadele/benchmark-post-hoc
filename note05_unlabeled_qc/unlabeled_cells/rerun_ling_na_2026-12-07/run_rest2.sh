#!/bin/bash
# Resume of run_rest.sh from mad_optimal_k.py (earlier steps passed), after the Ling-2024 mito/combined exclusion
# (CHANGES_ling_mito.md, 2026-12-08). Run in tmux session ling_na_rest2. File lists come from cutoff_eval/bin/fastlist.py
# and the original confidence_qc manifest; no listing of /cosmos result directories.
set -euo pipefail
N=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07
py=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
export PYTHONNOUSERSITE=1
MF=$N/cutoff_eval/results/manuscript_figure; mkdir -p $MF
echo "start rest2 $(date -Iseconds)"
cd $N/qc_mask_overlap && $py bin/mad_optimal_k.py
cd $N/qc_mask_overlap && $py bin/doublet_fractions.py --organism homo_sapiens
cd $N/confidence_qc && $py bin/cell_qc.py --organism homo_sapiens --workers 4
cd $N/confidence_qc && $py bin/confidence_qc.py
cd $N/cutoff_eval && $py bin/fig_s4_v4.py --mad_full --outdir $MF --png $MF/unlabeled_cutoff_v4_ling_na.png
cd $N && $py -I note5_numbers.py
echo "DOWNSTREAM_DONE $(date -Iseconds)"
$py -I $N/make_comparison.py > $N/logs/make_comparison.rest2.log 2>&1
echo "ALL_DONE $(date -Iseconds)"
