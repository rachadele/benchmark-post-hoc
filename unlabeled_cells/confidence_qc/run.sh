#!/usr/bin/env bash
# Regenerates every table and the figure of confidence_qc/. Run in tmux (the human cell_qc step reads ~90 GB of h5ads).
set -euo pipefail
cd "$(dirname "$0")"
PY="env PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python"
$PY bin/cell_qc.py --organism mus_musculus --workers 16
$PY bin/cell_qc.py --organism homo_sapiens --workers 24
$PY bin/confidence_qc.py
