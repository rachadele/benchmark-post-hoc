#!/usr/bin/env bash
# Usage: run_one.sh <mus_musculus|homo_sapiens> <study> <rf|knn|seurat> <study|sample> <subsample_ref>
# Output: runs/<study>/<classifier>/<mode>/ref_<subsample_ref>/
# sc-annotation-pipeline v2.2.0 branch, frozen worktree. History: 465552e for the first 36 ref_100 runs
# (now ref_100 for whole study, ref_100_capped for per sample, both run under compute.config with queueSize=2);
# d985985 (adds the GET_META output fix) for GSE214244.1 and every run launched by this version of the script,
# which uses compute_v2.config (pipeline's own queueSize). --process_samples false (whole study) or true (per sample).
# Same parameters for every classifier; no Gemma access (--use_gemma false --upload_gemma false).
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -uo pipefail
ORG=$1; ST=$2; CLF=$3; MODE=$4; NREF=$5
W=${WORKSPACE}/sc-annotation-pipeline-v220-frozen
P=${REPO_ROOT}/note07_08_compute_modes/pipeline_modes_compute
if [ $ORG = mus_musculus ]; then G=${WORKSPACE}/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true; PF=$W/params.mm.json;
else G=${WORKSPACE}/get_gemma_data.nf/all_homo_sapiens_samples; PF=$W/params.hs.json; fi
if [ $MODE = study ]; then PS=false; EXTRA=(-c $P/whole_study_memory.config); else PS=true; EXTRA=(); fi
R=$P/runs/$ST/$CLF/$MODE/ref_$NREF; mkdir -p $R; cd $R
mkdir $R/.launched 2>/dev/null || { echo "already launched"; exit 0; }
echo "$(git -C $W rev-parse --short HEAD)" > $R/pipeline_commit
printf 'sample,study_name,study_path\n%s,,%s\n' "$ST" "$G/mex/$ST" > $R/samplesheet.csv
nextflow -log $R/nf.log run $W/main.nf -profile singularity -params-file $PF --input $R/samplesheet.csv \
  --classifier $CLF --organism $ORG --census_version 2024-07-01 --subsample_ref $NREF --cutoff 0 --seed 42 \
  --use_gemma false --upload_gemma false --process_samples $PS \
  --outdir $R/out -work-dir $R/work -resume -c $P/compute_v2.config "${EXTRA[@]}" -with-trace $R/trace.txt > $R/log.txt 2>&1
echo "exit $? $(date -Is)" > $R/all_done
