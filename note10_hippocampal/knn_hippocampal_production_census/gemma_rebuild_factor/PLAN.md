# Plan: rebuild GSE152715.1 (41949) and GSE152715.2 (41967) pseudobulk from the RF v2.1.3 family CTA

Date 2026-10-28. Host https://gemma.msl.ubc.ca, build 2.0.1 df1b109e43 (REST and CLI /space/opt/bin/gemma-cli). Approved by the user (fix production 41949/41967).

## Staleness (pre/, read fresh 2026-10-28, check_state.py, mask_match.py)
- Cell type factors 74440/74441 (created 2026-10-20 from the kNN family CTA) hold 8 values whose terms equal the 8 RF family cell types. Factor values carry no per-cell membership; the server judged them compatible at the RF upload. Only the factor description still names the kNN CTA.
- Subsets 93640-93647 / 93648-93655 and aggregated QTs 626902 / 626903 were created by amaximo on 2026-10-28 20:41/20:47 UTC (not 10-20), 12 minutes before the RF upload, from the kNN family CTA with mask CLC 3371 / 3364: per sub-assay numberOfCells equals kNN-family counts minus masked cells in 32/32 sub-assays per experiment. Equal to RF counts in 1/32. So the pseudobulk data are stale.
- Family changed for 1953/21487 cells (9.1%) in 41949 and 2071/18171 (11.4%) in 41967 (pre/ vs post/ JSON in gemma_upload_v2.1.3).
- No DEAs, no processed vectors, no curation locks.

## Method (read from Gemma source at df1b109e)
- createCellTypeFactor -force would remove factor 74440 (experimentalFactorService.remove) and create a new one with the same 8 terms; the subsets are keyed by factor value, so the redo path would then fail and the subsets/sub-assays would need a separate delete and recreate. No gain: the factor values are identical in content. Not used.
- aggregateSingleCellData -redo -redoQt <old QT>: removes only the old aggregated vectors and QT (keeps the sub-assay dimension, subsets, factor), re-aggregates from the preferred (RF family) CTA via the factor-value term mapping, and rewrites numberOfCells per sub-assay.
- Command: `gemma-cli aggregateSingleCellData -e <id> -cta <RF family CTA name> -redo -redoQt <old QT> -p -nopost </dev/null`. -p because the old QT is preferred. -nopost because the existing state has no processed vectors (amaximo's run made none); post-processing is a separate decision.
- Mask: auto-detected (the single CLC of category mask, 3371 / 3364; -mask takes no value in this CLI, first preflight failed to parse with "-mask 3371").
- Preflight: same command with -writeCellTypeMapping (prints mapping, returns before any write).
- Order: 41949 canary, read back (verify.py), then 41967.

## Stop conditions
Anything deleted beyond old QT 626902/626903 vectors: stop. Mapping not complete (8 RF types -> 8 FVs): stop.
