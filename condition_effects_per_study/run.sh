#!/usr/bin/env bash
# Regenerate every TSV, the figure and both manifests.
set -euo pipefail
cd "$(dirname "$0")"
PY=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
$PY condition_effects.py > run.log 2>&1
$PY fig_condition_effects.py >> run.log 2>&1
