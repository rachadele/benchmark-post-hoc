#!/usr/bin/env bash
# Regenerate every table and the manifest (a few seconds).
set -euo pipefail
cd "$(dirname "$0")"
/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I analyze.py > run.log 2>&1
