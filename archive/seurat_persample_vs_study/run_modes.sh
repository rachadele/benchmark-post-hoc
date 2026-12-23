#!/usr/bin/env bash
# Seurat classifier on GSE124952 and GSE185454 with the corrected mouse reference (seurat-classifier ddc0c4d + cherry-picks 2211947, 942b491, 8120c1a, uncommitted).
# Mode study: whole study input (process_samples false). Mode sample_h5ad: the 19 benchmark per-sample h5ads, each its own input. No Gemma access.
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -uo pipefail
W=${WORKSPACE}/sc-annotation-pipeline-seurat-reffix
R=${REPO_ROOT}/archive/seurat_persample_vs_study/results
B=${WORKSPACE}/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true/mex
cd $R
COMMON=(-profile singularity --classifier seurat --organism mus_musculus --census_version 2024-07-01 --subsample_ref 100 --cutoff 0 --seed 42 --use_gemma false --upload_gemma false --process_samples false -work-dir $R/work -resume)
bash $W/scripts/reference_inputs.sh check > $R/reference_inputs_check.txt 2>&1 || { echo "reference input check failed" > $R/all_done; exit 1; }
nextflow -log $R/nf_study.log run $W/main.nf "${COMMON[@]}" --study_paths "$B/GSE124952 $B/GSE185454" --outdir $R/study -with-trace $R/trace_study.txt > $R/log_study.txt 2>&1
echo "study exit $?" >> $R/run_status.txt
nextflow -log $R/nf_sample_h5ad.log run $W/main.nf "${COMMON[@]}" --study_paths $R/sample_h5ad_paths.txt --outdir $R/sample_h5ad -with-trace $R/trace_sample_h5ad.txt > $R/log_sample_h5ad.txt 2>&1
echo "sample_h5ad exit $?" >> $R/run_status.txt
echo finished > $R/all_done
