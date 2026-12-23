#!/usr/bin/env bash
# Regenerates benchmark-post-hoc outputs; one line per producer.
source "$(dirname "${BASH_SOURCE[0]}")/./config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -euo pipefail
BPH=$(cd "$(dirname "$0")" && pwd)
PY=${CONDA_ENVS}/scanpyenv/bin/python

# Candidate Figure S5C (best reference per classifier over 2,000 study resamples) and combined S5 A-C
(cd "$BPH/note06_references/bootstrap_rank_summaries" && PYTHONNOUSERSITE=1 "$PY" fig_bootstrap_best_reference.py)
