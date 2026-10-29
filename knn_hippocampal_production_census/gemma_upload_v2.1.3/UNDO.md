# Undo / state record (2026-10-28)
New (protocol 107576 sc-pipeline-2.1.3-rf-census20240701-ref1710b1-n500-cutoff0):
- 41949 GSE152715.1: class 436556, subclass 436557, family 436558 (preferred)
- 41967 GSE152715.2: class 436559, subclass 436560, family 436561 (preferred)
Rollback of the upload: `gemma-cli deleteSingleCellData -e <GSE> -deleteCta <id>` per new CTA, then restore preferred on the old family CTA (436550 / 436554).
Old kNN CTAs (protocol 107575), kept, no longer preferred: 41949 436549/436550/436552; 41967 436553/436554/436551.
Full old CTAs with per-cell cellTypeIds: pre/41949.singleCellDimension.json, pre/41967.singleCellDimension.json.
Untouched: cell type factors 74440/74441 (server found them compatible), subsets 93640-93647 / 93648-93655, QC CLCs 3371-3377 / 3364-3370, no DEAs.

## Deletion of old kNN CTAs (2026-10-28, user approved)
Deleted with `gemma-cli deleteSingleCellData -e <id> -deleteCta <cta>` one at a time (logs in delete_logs/): 41949: 436549, 436550, 436552; 41967: 436553, 436551, 436554. Read back: each experiment now holds only the three v2.1.3 CTAs (family preferred); cell type factors 74440/74441 and eight subsets each unchanged. The old CTAs, with per-cell assignments, are in pre/*.singleCellDimension.json for a reload if ever needed.
