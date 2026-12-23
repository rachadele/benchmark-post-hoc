#!/bin/bash
# Splice the 2026-11-06 human Seurat whole_cortex ref_500 rescore (fix_hs_seurat_ref500.sh) into the knn-and-ma-et-al
# results tree read by evaluation_summary.nf. Old seurat/<study>/whole_cortex dirs are moved (not deleted) to a sibling
# tree gap_false.stale_seurat_ref500_2026-11-06 (outside every results glob). New dirs hold only the two files the old
# ones held per query (predicted_meta/*.predictions.<cutoff>.tsv.gz, label_transfer_metrics/*.summary.scores.tsv.gz);
# the per-study multiqc report and qc_plots (QC_REPORTING is off in score/) stay in the backup. Writes splice_manifest.tsv.
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -euo pipefail
NEW=${NF_RESULTS}/annotation-benchmark-hs-seurat-ref500-2026-11-06/score/ref_500
G=${NF_RESULTS}/knn-and-ma-et-al/2024-07-01/homo_sapiens/100/dataset_id/SCT/gap_false
BK=$G.stale_seurat_ref500_2026-11-06
OUT=${REPO_ROOT}/note10_hippocampal/hippocampal_leakage_probs/splice_manifest.tsv
[ -e $BK/.done ] && { echo "already spliced"; exit 0; }
printf 'path\told_sha256\tnew_sha256\tbackup_path\n' > $OUT
for c in 0 0.05 0.1 0.15 0.2 0.25 0.5 0.75; do
  for sd in $NEW/cutoff_$c/seurat/*/whole_cortex; do
    s=$(basename $(dirname $sd)); dst=$G/ref_500/cutoff_$c/seurat/$s/whole_cortex; bk=$BK/ref_500/cutoff_$c/seurat/$s/whole_cortex
    [ -d $dst ] || { echo "missing old $dst"; exit 1; }
    mkdir -p $(dirname $bk); mv $dst $bk; mkdir -p $dst
    for q in $sd/*/; do q=$(basename $q)
      for sub in predicted_meta label_transfer_metrics; do
        mkdir -p $dst/$q/$sub
        for f in $sd/$q/$sub/*; do
          b=$(basename $f); cp -p $f $dst/$q/$sub/$b
          o=$( [ -e $bk/$q/$sub/$b ] && sha256sum $bk/$q/$sub/$b | cut -d' ' -f1 || echo NA)
          printf '%s\t%s\t%s\t%s\n' $dst/$q/$sub/$b $o $(sha256sum $dst/$q/$sub/$b | cut -d' ' -f1) $bk/$q/$sub/$b >> $OUT
        done
      done
    done
  done
done
touch $BK/.done; echo "SPLICE_DONE $(date -Is) rows $(($(wc -l < $OUT)-1))"
