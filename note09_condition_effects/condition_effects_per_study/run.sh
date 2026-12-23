#!/usr/bin/env bash
# Regenerate every TSV, the figure and both manifests.
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -euo pipefail
cd "$(dirname "$0")"
PY=${CONDA_ENVS}/scanpyenv/bin/python
$PY condition_effects.py > run.log 2>&1
$PY fig_condition_effects.py >> run.log 2>&1
