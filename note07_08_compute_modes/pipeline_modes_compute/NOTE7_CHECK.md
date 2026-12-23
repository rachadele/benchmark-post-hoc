# Note 7 and Figure S6 check

No job ran (placeholder session); the read-only check passed. Code: sc-annotation-pipeline main 98d0a4a (scheduling unchanged since v2.2.0, which the runs used). Values: `recheck_values.tsv`, from `compute_summary.tsv`/`compute_by_stage.tsv` (123 runs, as Figure S6).

## 1. Per-sample steps

Once per sample: scVI query embedding (`subworkflows/local/process_queries/main.nf:22-31`; no scVI training, `bin/classify_utils.py:62-67`), RF/kNN fitting plus prediction (`classify_celltypes/main.nf:37-40`, `bin/scvi_classify.py:82`), Seurat anchors (`classify_celltypes/main.nf:29-32`) and QC (`qc_reporting/main.nf:42-60`). Once per run: Census reference and Seurat reference (`prepare_reference/main.nf:26-32`, `classify_celltypes/main.nf:28`). Traces agreed (median 15 tasks per step, `task_counts_ref500.tsv`). Per-sample CPU exceeded whole-study CPU by 1.19 to 1.61x (median over studies), from query, classification and QC; reference CPU did not differ. The claim holds, but not in every study (3 to 6 of 7).

## 2. Numbers (median over studies)

- scVI 1.5 h: 1.43 (RF 1.46, kNN 1.40); mismatch, say 1.4. Seurat 3.7: OK.
- Classification 13 to 21x CPU, 4 to 8x memory: 13.3, 16.7, 20.5; 3.8, 3.6, 7.9. OK.
- Wall 0.22 vs. 0.42 h, memory 7.2 vs. 16 GB: OK, but the lines pool all runs; studies first gives 0.19/0.38 h and 6.9/15.5 GB. Caption 16 vs. S6F 16.4: use 16.4.
- 67 GB: 66.7, PTSDBrainomics. OK.
- RF 11 min, 7.8 GB: OK at 500 only (10.9 min, 6.8 GB over all sizes).

Seurat slopes differ from scVI: CPU fold 500/50 1.36 (per sample) and 1.87 (whole study) vs. 1.04 to 1.15; per-sample memory 2.43 vs. 1.16.

## 3. Simpler Figure S6

Keep A (CPU), B (wall) and F; move D/E ratios to text; drop C (F covers memory). Show 500 only, adding 50 to A to show the Seurat slope.

## Open questions

Pooled-run or study-first medians?

## Manifest (sha256)

- compute_summary.tsv 87aa5f02333bf042d2031584c8249211f30828ebe74e3ca04157f20f704b9215
- compute_by_stage.tsv 891b1f7d3436f905ad7b634c13642ec9c57d6eefb66729683e94871647f7934b
- recheck_values.tsv 3a4a7a3673a16e5f5e1bca5cd5f4208c0b73d1d352ab1f2a56b9ae0ba822b96e
- task_counts_ref500.tsv 21a38c3c32fa38e9452447fb2694e1bc109dce88fd35603dacc2d929d902f84c
- scripts/recheck.py 7c8ef6dea6f176ad99f6d1b3d1b19d31c0c16329447a873680ddbb57e9a78a9d
