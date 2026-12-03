#!/bin/bash
# Regenerate every paper-count and paper-threshold result for both species from the Gemma inputs
# (get_gemma_data.nf outdirs in bin/studies.py) and the local Zotero PDFs.
# Python env: scanpyenv, exported in ../envs/scanpyenv.yml (conda env export --no-builds).
# The curation scripts need only the standard library and pdftotext (poppler 24.04, r4.3 env).
# Mouse paper counts (split_composition.py, compare_paper_counts.py) also run inside main.nf. Their paper numbers are
# assets/paper_reported_counts.tsv (hand-curated 2026-09-30); curate_paper_counts_mm.py checks each against its PDF quote.
# Usage (from anywhere): bash run_paper_checks.sh   (takes about 20 min; run it in tmux)
set -euo pipefail
cd "$(dirname "$0")"
. ../config/load_paths.sh   # CONDA_ENVS and other roots (config/paths.env)
PY=$CONDA_ENVS/scanpyenv/bin/python
export PATH=$CONDA_ENVS/r4.3/bin:$PATH  # pdftotext

# 1. paper numbers from the PDFs (exit 1 if any quote is not found on its page)
python3 -I bin/curate_paper_counts_hs.py assets/paper_reported_counts_hs.tsv
python3 -I bin/curate_paper_counts_mm.py assets/paper_reported_counts_mm_quotes.tsv
python3 -I bin/curate_paper_thresholds.py assets/paper_qc_thresholds.tsv

# 2. paper counts vs disk
$PY bin/compare_paper_counts_hs.py
$PY bin/split_composition.py
$PY bin/compare_paper_counts.py

# 3. gene floor (human) and every paper threshold (both species)
$PY bin/paper_gene_floor_hs.py
for org in mus_musculus homo_sapiens; do
  $PY bin/paper_threshold_check.py --organism "$org" --workers 16
done
