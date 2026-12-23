#!/bin/bash
# One sequential copy of the reference caches (read only on /cosmos) so the runs do not hammer that server.
set -euo pipefail
O=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_plus_unknown; C=/cosmos/data/nextflow-eval-pipeline/results/cache; D=$O/nf/refroot/results/cache
for x in census-map-fixes/mus_musculus knn-and-ma-et-al/homo_sapiens; do
  p=$x/2024-07-01/brain/dataset_id/sub_500; mkdir -p $D/refs/$p $D/refs_seurat/$p/SCT/dims_50/feat_2000
  rsync -a $C/refs/$p/refs $C/refs/$p/figures $D/refs/$p/
  rsync -a $C/refs_seurat/$p/SCT/dims_50/feat_2000/batch_true $D/refs_seurat/$p/SCT/dims_50/feat_2000/
  s=${x#*/}; mkdir -p $D/scvi_model/$s; rsync -a $C/scvi_model/$s/2024-07-01 $D/scvi_model/$s/
done
mkdir -p $O/nf/queries/GSE247339.2_baseline/h5ad
rsync -a /cosmos/data/nextflow-eval-pipeline/unlabeled_queries/mouse_ratio_native/h5ad/GSE247339.2 $O/nf/queries/GSE247339.2_baseline/h5ad/
echo COPY_DONE $(date -Is)
