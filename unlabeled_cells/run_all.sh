#!/usr/bin/env bash
# Regenerate every table and figure in this repo, in dependency order.
# Usage: bash run_all.sh            (main analyses)
#        bash run_all.sh --check    (also re-verify the GSE199460.2 label fix)
# Inputs: get_gemma_data.nf mouse outdir (mex, author CTAs, sample metadata), pipeline QC masks or qc_counts/.
# The one-time GSE199460.2 fix (scripts/gse199460_fix/2_apply_fix.py) is NOT rerun here; it rewrites shared inputs.
set -euo pipefail
cd "$(dirname "$0")"
P=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python

if [[ -n "$(git status --porcelain -- scripts)" ]]; then
    echo "scripts/ has uncommitted changes; commit first so manifests record real code" >&2; exit 1
fi

# 1. labeled vs unlabeled QC metrics and unlabeled:labeled ratios (reads raw mex; slowest step)
$P scripts/qc_labeled_vs_unlabeled.py
# 2. sample composition of each Gemma split (needs 1)
$P scripts/split_composition.py
# 3. paper-reported vs on-disk counts (needs 1 and 2, plus results/paper_counts/paper_reported_counts.tsv)
$P scripts/compare_paper_counts.py
# 4. unannotated cells: masked vs unmasked, masked cells' annotation status, predicted cell types
$P scripts/unannotated_cells.py
# 5. QC threshold sweep (nmads, UMI and gene floors)
$P scripts/threshold_sweep.py

if [[ "${1:-}" == "--check" ]]; then
    # GSE199460.2: rematch GEO labels to Gemma barcodes, then test they map through the eval pipeline
    $P scripts/gse199460_fix/1_match_labels.py
    $P scripts/gse199460_fix/3_test_label_mapping.py
fi
echo "done; commit results/ and figures/"
