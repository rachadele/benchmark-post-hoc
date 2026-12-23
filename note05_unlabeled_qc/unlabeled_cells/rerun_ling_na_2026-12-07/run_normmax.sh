#!/bin/bash
# Combined MAD score -> cutoff-normalized max (Rachel, 2026-12-09): max_i(d_i / c_i), c = 5 (UMI, genes, resid), 20 (mito).
# Run in tmux session normmax. Reuses the per-cell distance tables (no mex or h5ad rereads). Every results folder it
# overwrites is first copied to *_pre_normmax_2026-12-09. Mouse folders that were symlinks into the original
# unlabeled_cells tree become real folders here, so that tree is not written.
set -euo pipefail
N=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07
O=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells
py=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
export PYTHONNOUSERSITE=1
B=_pre_normmax_2026-12-09
MF=$N/cutoff_eval/results/manuscript_figure
echo "start normmax $(date -Iseconds)"

# 1. mouse qc_mask_overlap results: symlink -> real folder of per-subfolder symlinks; mad_sweep_full a real copy
QM=$N/qc_mask_overlap/results/mus_musculus
if [ -L $QM ]; then
  rm $QM; mkdir $QM
  for d in $O/qc_mask_overlap/results/mus_musculus/*; do
    b=$(basename $d); [ "$b" = mad_sweep_full ] && continue; ln -s $d $QM/$b
  done
  cp -a $O/qc_mask_overlap/results/mus_musculus/mad_sweep_full $QM/mad_sweep_full
fi
# mouse cell_qc: symlink -> real copy
CQ=$N/confidence_qc/results/mus_musculus/cell_qc
if [ -L $CQ ]; then rm $CQ; cp -a $O/confidence_qc/results/mus_musculus/cell_qc $CQ; fi

# 2. backups (never overwrite an existing backup)
bk() { [ -e "$1$B" ] || cp -a "$1" "$1$B"; }
for o in homo_sapiens mus_musculus; do bk $N/qc_mask_overlap/results/$o/mad_sweep_full; bk $N/confidence_qc/results/$o/cell_qc; done
bk $N/qc_mask_overlap/results/mad_optimal_k
[ -e $N/confidence_qc/results$B ] || cp -aL $N/confidence_qc/results $N/confidence_qc/results$B
bk $MF
[ -e $MF/unlabeled_cutoff_v4_ling_na.pre_normmax.png ] || cp -a $MF/unlabeled_cutoff_v4_ling_na.png $MF/unlabeled_cutoff_v4_ling_na.pre_normmax.png
[ -e $N/note5_old_vs_new$B.tsv ] || cp -a $N/note5_old_vs_new.tsv $N/note5_old_vs_new$B.tsv
echo "backups done $(date -Iseconds)"

# 3. sweeps from the saved per-cell distances (input = the backup copy)
for o in homo_sapiens mus_musculus; do
  cd $N/qc_mask_overlap && $py bin/mad_sweep.py --organism $o --full_roc \
    --from_distances $N/qc_mask_overlap/results/$o/mad_sweep_full$B/cell_distances.tsv.gz
done
cd $N/qc_mask_overlap && $py bin/mad_optimal_k.py
# 4. d_combined in cell_qc, then rho
for o in homo_sapiens mus_musculus; do cd $N/confidence_qc && $py bin/recombine_d.py --organism $o; done
cd $N/confidence_qc && $py bin/confidence_qc.py
# 5. Figure S4 and Note 5 numbers
cd $N/cutoff_eval && $py bin/fig_s4_v4.py --mad_full --outdir $MF --png $MF/unlabeled_cutoff_v4_ling_na.png
cd $N && $py -I note5_numbers.py
echo "NORMMAX_DONE $(date -Iseconds)"
