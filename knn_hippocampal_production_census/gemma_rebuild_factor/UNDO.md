# Undo / state record (2026-10-28)

## Before (pre/, read fresh from production)
- 41949: cell type factor 74440 (FVs 382712-382719), subsets 93640-93647 (group 52518), aggregated QT 626902 "10x MEX aggregated by cell type (log2cpm)" preferred, built 2026-10-28 20:42 UTC by amaximo from the kNN family CTA 436550 with mask CLC 3371. Per sub-assay numberOfCells: pre/41949.subassay_cell_counts.tsv.
- 41967: factor 74441, subsets 93648-93655 (group 52519), aggregated QT 626903, built 20:47 UTC by amaximo from kNN family CTA 436554 with mask CLC 3364. pre/41967.subassay_cell_counts.tsv.

## Change
`aggregateSingleCellData -redo -redoQt <old QT> -p -nopost` removes the old aggregated vectors and QT and writes a new preferred aggregated QT on the same sub-assays from the RF family CTA (436558 / 436561). Factor and subsets are kept.

## Undo
The old aggregated vectors cannot be restored directly. To reproduce them: reload the kNN family CTA from pre/*.singleCellDimension.json in gemma_upload_v2.1.3 (loadSingleCellData -loadCta ... -preferredCta -keepCtf), then rerun `aggregateSingleCellData -e <id> -redo -redoQt <new QT> -p -nopost`.

## Done (2026-10-28 21:49-21:51 UTC)
- 41949: old QT 626902 (23027 vectors) deleted; new preferred QT 626904 from CTA 436558, mask 3371. Verified 32/32 sub-assays, 20912 cells (post/verify_41949.txt).
- 41967: old QT 626903 deleted; new preferred QT 626905 from CTA 436561, mask 3364. Verified 32/32, 17527 cells (post/verify_41967.txt).
- Kept: factors 74440/74441 and their FVs, subsets 93640-93655, sub-assays. Factor descriptions still name the deleted kNN CTA (text only). No processed vectors (-nopost), as before.
