# GSE199460.2 author label fix (one-off)

Gemma's author labels for GSE199460.2 were chance barcode collisions: the sample names are swapped between the author table and Gemma/GEO. These scripts fixed the local benchmark inputs on 2026-09-30. They are not part of `main.nf`, and they belong with the Gemma curation work (PavlidisLab/GemmaCuration#651).

1. `1_match_labels.py`: matches the GEO author table (`external/GSE199460/`) to Gemma barcodes by barcode overlap and writes `results/gse199460/` (CTA-format labels, per-sample match, cross-match table)
2. `2_apply_fix.py`: one-time. It backs up and rewrites the shared GSE199460.2 CTA, metadata and h5ads in `get_gemma_data.nf`. It refuses to rerun once the backup exists.
3. `3_test_label_mapping.py`: checks that every label maps through the eval pipeline's relabel and census-map steps

Outputs stay in `results/gse199460/`, because the Gemma ticket and the benchmark tracker cite those paths.
