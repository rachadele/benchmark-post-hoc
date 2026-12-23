#!/usr/bin/env bash
# Read-only: record NCBI and Gemma symbols for human COX1 (4512) and mouse Cox1 (17708).
set -euo pipefail
out=$(dirname "$0")/gene_symbols; mkdir -p "$out"
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&id=4512,17708,4549,17724&retmode=json" > "$out/ncbi_esummary.json"; sleep 1
curl -s "https://gemma.msl.ubc.ca/rest/v2/" > "$out/gemma_build.json"; sleep 1
for g in 4512 17708; do curl -s "https://gemma.msl.ubc.ca/rest/v2/genes/$g" > "$out/gemma_gene_$g.json"; sleep 1; done
date -Iseconds > "$out/fetched_at.txt"
