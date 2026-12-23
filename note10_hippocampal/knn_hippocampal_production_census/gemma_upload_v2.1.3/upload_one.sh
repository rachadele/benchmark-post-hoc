#!/bin/bash
# Usage: upload_one.sh <GSE>. Mirrors LOAD_CTA of sc-annotation-pipeline v2.1.3 against production gemma-cli.
source "$(dirname "${BASH_SOURCE[0]}")/../../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -euo pipefail
GSE=$1
D=${REPO_ROOT}/note10_hippocampal/knn_hippocampal_production_census/gemma_upload_v2.1.3
R=${REPO_ROOT}/note10_hippocampal/knn_hippocampal_production_census/rerun_v2.1.3/results/$GSE/predicted_celltypes
PROTOCOL="sc-pipeline-2.1.3-rf-census20240701-ref1710b1-n500-cutoff0"
read -r -d '' DESC <<'X' || true
Cell type annotations from sc-annotation-pipeline version 2.1.3; classifier: rf on scVI embeddings (reference and query normalized and embedded with scVI); CELLxGENE Census version: 2024-07-01; reference collections: A taxonomy of transcriptomic cell types across the isocortex and hippocampal formation | An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types; reference tag: 1710b1; subsample_ref: 500; cutoff: 0; repository: https://github.com/PavlidisLab/sc-annotation-pipeline
X
L=$D/logs/$GSE.log
echo "[$(date -Is)] start $GSE" | tee -a $L
sha256sum $R/${GSE}_{class,subclass,family}_cell_type.tsv | tee -a $L
set +e
gemma-cli addProtocol -name "$PROTOCOL" -description "$DESC" >> $L 2>&1; s=$?
set -e
if [ $s -ne 0 ] && ! grep -q "There is already a protocol object with this name" $L; then echo "addProtocol failed $s" | tee -a $L; exit $s; fi
for level in class subclass family; do
  extra=""; [ $level = family ] && extra="-preferredCta -keepCtf"
  echo "[$(date -Is)] loadCta $GSE $level $extra" | tee -a $L
  gemma-cli loadSingleCellData -loadCta -e $GSE -ctaFile $R/${GSE}_${level}_cell_type.tsv $extra \
     -ctaName "${PROTOCOL}-${level}" -ctaProtocol "$PROTOCOL" -replaceCta --data-type NULL -ignoreSamplesLackingData </dev/null >> $L 2>&1
  echo "[$(date -Is)] done $level exit $?" | tee -a $L
done
echo "[$(date -Is)] COMPLETE $GSE" | tee -a $L
