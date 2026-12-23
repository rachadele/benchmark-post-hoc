# Production Gemma inventory of sc-pipeline CTAs

## Methods

On 2026-10-28 we read production Gemma (gemma.msl.ubc.ca, build df1b109e, 25,712 datasets) through REST GETs only, at about two requests per second. gemdsql.py was not usable here (no read-only database password in this machine's credential stores), so we made no SQL queries. We took 859 single-cell datasets (numberOfCells set, or a scRNA-seq/snRNA-seq assay tag) and read every CTA on each preferred single-cell dimension (crawl.py, crawl_extra.py). meta.py fetched taxon, organism-part tags and audit events. build_tables.py wrote the tables. The protocol list held nine sc-pipeline protocols. kNN first entered the pipeline code on 2026-09-29, and earlier releases had only RandomForest.

## Results

summary.json: 709 sc-pipeline CTAs on 271 experiments. Only protocol 107575 (2.1.1-knn) used kNN: CTAs 436549 to 436554 on GSE152715.1 (Ammon's horn, hippocampal fraction 0.929) and GSE152715.2 (neocortex, 0.805). No other mouse non-hippocampal dataset exceeded 0.196 (101 RF dataset-protocol pairs). knn_derived_objects.tsv lists what came from the kNN CTAs: cell type factors 74440 and 74441 (eight values each) plus seven QC cell-level characteristics per dataset. Neither experiment had subsets, subset groups, DEAs, pseudobulk quantitation types or author CTAs. Local Nextflow histories since 2026-09-29 held no other kNN run with upload on.

## Limits

We read only preferred quantitation types, and 311 datasets had none. Seven CTAs had no audit date. manifest.json gives sha256 and ingest times.
