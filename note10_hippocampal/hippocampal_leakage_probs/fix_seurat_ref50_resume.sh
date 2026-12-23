#!/bin/bash
# Continue fix_seurat_ref50.sh after predict (2026-11-05). Predict ref_50 rebuilt correct Seurat references, but
# PREDICT_SEURAT published probs.tsv.gz under <query>_processed.rds/ (query path is now an .rds), and -resume does not
# overwrite published files. We moved the 272 new probs into <query>/ and moved the stale live Seurat score outputs and
# the evaluation summary gap_false dir aside (stale_seurat_ref50_2026-11-05/replaced_live, gap_false.stale_seurat_ref50_2026-11-05).
# This script skips predict (rerunning it would republish into the misnamed dirs) and runs split, score and summary.
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -euo pipefail
D=${REPO_ROOT}/note10_hippocampal/hippocampal_leakage_probs
ES=${WORKSPACE}/evaluation_summary.nf/2024-07-01/mus_musculus_split_taxonomy
source ${CONDA_ENVS}/../etc/profile.d/conda.sh; conda activate scanpyenv
echo "=== split + score (0, 0.5) ref_50 $(date -Is)"
bash "$D/run_score.sh" 50
echo "=== score all cutoffs ref_50 $(date -Is)"
bash "$D/run_score_allcutoffs.sh" 50
echo "=== evaluation summary $(date -Is)"
bash "$ES/run.sh"
echo "SEURAT50_FIX_DONE $(date -Is)"
