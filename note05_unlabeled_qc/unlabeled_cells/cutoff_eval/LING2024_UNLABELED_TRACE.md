# Ling-2024 author-unlabeled cells: trace

## Source of the 10,485

`qc_mask_overlap/bin/label_coverage.py` read Gemma files, not GEO: `get_gemma_data.nf/all_homo_sapiens_samples/mex/Ling-2024/*/barcodes.tsv.gz` (191 samples, 1,228,450 barcodes) and `cell_type_assignments/Ling-2024.celltypes.tsv`. Unlike the other studies, the Gemma CTA lists every Ling-2024 barcode; 10,485 rows carry the literal label "NA", which the script counted as unlabeled. All 191 samples matched and no label was missing from the barcodes, so sample IDs and barcodes agreed.

## Where they were lost

1. Gemma h5ads (`all_homo_sapiens_samples/h5ad/Ling-2024`): 1,217,965 cells, 0 "NA". `get_gemma_data.nf/bin/process_query_samples.py` (line 106) drops cells whose `cell_type` is NaN, and pandas reads "NA" as NaN.
2. `annotation-benchmark/scripts/build_unlabeled_queries.py` (run by `scripts/run_human_unlabeled_predict.sh`) defines unlabeled as "barcode absent from the CTA" and ignores the label value. Every Ling-2024 barcode is in the CTA, so it added 0 `author_unlabeled` rows (GSE157827 got 9,896, GSE237718 123,562, GSE211870 1,989). The 10,485 stayed with an empty label, and the regenerated h5ads (`/cosmos/data/nextflow-eval-pipeline/unlabeled_queries/human_ratio_native/h5ad/Ling-2024`) again held 1,217,965 cells and 0 `author_unlabeled`.
3. The benchmark queries (191 Ling-2024 files in `predictions/human_unlabeled_ratio_native/ref_500/queries`) therefore had none to subsample.

## Verdict

A bug, not a deliberate exclusion. The Gemma h5ads drop unlabeled cells for every study by design; the loss that mattered was step 2, where the add-back missed them. To include them, the build script should also treat CTA rows with an empty or "NA" label as unlabeled, then rebuild the Ling-2024 queries and rerun predict and score for that study.
