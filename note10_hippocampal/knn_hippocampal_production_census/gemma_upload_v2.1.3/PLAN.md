# Plan: upload sc-annotation-pipeline v2.1.3 CTAs for GSE152715.1 (41949) and GSE152715.2 (41967)

Date 2026-10-28. Host: production, REST https://gemma.msl.ubc.ca (build 2.0.1, df1b109e); CLI /space/opt/bin/gemma-cli (ref production -> builds/df1b109e..., DB prod-db).

## What the pipeline upload does (read from source and CLI bytecode)
- LOAD_CTA (modules/local/load_cta/main.nf): addProtocol (exit 2 on duplicate name is ignored), then
  `loadSingleCellData -loadCta -e <GSE> -ctaFile <file> [-preferredCta if level==family] -ctaName <protocol>-<level> -ctaProtocol <protocol> -replaceCta --data-type NULL -ignoreSamplesLackingData`.
- -replaceCta replaces only an exact-name match. The new names (sc-pipeline-2.1.3-rf-...) differ from the old (sc-pipeline-2.1.1-knn-...), so the three old CTAs stay; three new ones are added.
- SingleCellExpressionExperimentServiceImpl.createCellTypeAssignment: a preferred new CTA unsets preferred on every other CTA, then calls createCellTypeFactor. That keeps an existing cell type factor when it is compatible (each factor value maps to exactly one cell type of the new CTA); otherwise (default, no -keepCtf) it REMOVES the old factor and creates a new one.
- Old factors 74440/74441 have the same eight family labels/URIs the new family CTAs use, so they should be kept. To guarantee nothing is deleted, the family load adds -keepCtf (deviation from LOAD_CTA, logged). The cell-type subsets (93640-93647, 93648-93655; groups 52518/52519) hang off those factors and are not touched.
- Why not relaunch nextflow: the run used --use_staging true, which DOWNLOAD_STUDIES and GET_META take as input; switching to production (use_staging false) would invalidate the cache and recompute everything. Also upload_gemma true would load CLC, mask and MultiQC (LOAD_CLC/LOAD_MASK use -replaceClc, deleting and recreating the seven QC CLCs). So the CTA commands are run directly, as LOAD_CTA does, for the two datasets only. CLCs, mask and MultiQC are not uploaded.

## Decisions
- New family CTA becomes preferred; old kNN family CTAs lose preferred (done by the server).
- Protocol: sc-pipeline-2.1.3-rf-census20240701-ref1710b1-n500-cutoff0 (ctaProtocol(params), ref tag = sha256 of sorted collections, first 6 hex = 1710b1).
- One dataset at a time: GSE152715.1, verify from REST, then GSE152715.2.
- Deleting old CTAs: NOT done here; stop and report (needs direct user confirmation). Undo info: pre/*.singleCellDimension.json holds full old CTAs with per-cell cellTypeIds.
- Old factor, subsets, QC CLCs: untouched.

## Pre-state (pre/, read 2026-10-28 13:52, no cache)
41949: CTAs 436549 class, 436550 family (preferred), 436552 subclass; factor 74440; 8 subsets; 7 CLCs; no DEA. Locks: none.
41967: CTAs 436553 class, 436554 family (preferred), 436551 subclass; factor 74441; 8 subsets; 7 CLCs; no DEA. Locks: none.

## Expected after
Hippocampal fraction of glutamatergic (class hippocampal neuron / family glutamatergic neuron): 41949 7329/14218 = 0.515; 41967 581/12620 = 0.046 (rerun_v2.1.3/per_dataset.tsv).
