# Paper extraction provenance

The laptop Claude Code session ("single_cell_parent_folder path", reached over Remote Control) sent this on 2026-09-30, and it is reproduced word for word below. It records how `/Users/Rachel/Documents/pavlab/mouse_study_qc_from_papers.md` was made. `docs/mouse_study_qc_from_papers.md` condenses that file. The extracted text files and GEO sample lists, with a SHA256SUMS.txt, are kept on the laptop at `/Users/Rachel/Documents/pavlab/paper_extraction_provenance/` and are not in this repo.

---

Provenance for mouse_study_qc_from_papers.md. One block per step. Times are local (PDT), 2026-09-30, taken from file modification times where I did not log a time.

CORRECTION FIRST: line 5 of the file said Burns's SI is not in the PDFs. That was wrong. Burns's SI IS in local Zotero storage (attachment YUIJZ33I, pnas.2116797119.sapp.pdf) and I never searched it. I have fixed line 5 in the laptop copy; the server copy needs the same fix (new text: "No supplement was read. Burns's SI PDF is in local Zotero storage (attachment YUIJZ33I) but I did not search it; Fournier's eFigures and the Gaunt, Zhang, Bhattacherjee and Chen supplements are not in local storage.").

1. FINDING THE PAPERS (Zotero MCP, ~10:15-10:26)
- list_collections() on My Library and on group 13293 returned truncated lists (server bug: no paging; issue ppavlidis/zotero-mcp#1). single_cell_parent_folder and "mus musculus" did not appear. search_items for "mus musculus", "single_cell_parent_folder", "GSE124952" returned 0 items.
- Rachel supplied the citekey zhangThyroidHormoneT42024. search_items("zhangThyroidHormoneT42024") returned 0; search_items("Zhang thyroid hormone T4 2024") returned item DT8GNPBB, whose collections field was ["UHSIQ3MT"].
- get_collection_items(collection_key="UHSIQ3MT", limit=100) returned 21 records (7 papers plus attachments).
- get_children(item_key) was called only for AM7U4VFP (Bhattacherjee), QGRVGQNL (Fournier), DT8GNPBB (Zhang) and S97WAVFC (Gaunt).
- Later (after patching list_collections) the full list showed UHSIQ3MT "mus musculus" under V2Z5B7PA "queries" < 7EJ4TCEM "references" < AH8M9VK3 "benchmarking datasets" < GVYDXPK5 "single_cell_parent_folder". A second "mus musculus" (KMNFVYP9, 3 items, under references) exists; I did not read it. UHSIQ3MT also has a subcollection "developmental" (Q9HPAZHI, 2 items) that I did not read.
Item keys: Bhattacherjee AM7U4VFP; Fournier QGRVGQNL; Zhang DT8GNPBB; Gaunt S97WAVFC; Burns JXK6CVBG; Chen 4TK7ZIBM; Sreenivasan R9HTB2TZ (not in the seven).

2. PDFs (local Zotero storage; sha256)
Attachment key, sha256, path under /Users/Rachel/Zotero/storage/<key>/:
- 5KS3TSSZ a755d960d5751da4c15e858d7139887b83845e1522948e1de97f8d414993255d  Bhattacherjee et al. - 2019 - ...addict.pdf
- Q5YR85PS 45bd1be1e35df46a2d366f07a8ae1c073b5781a2f072356b27b1f3426f0be5c7  Fournier et al. - 2023 - ...Autoi.pdf
- 3RYVWBSY 82ef75552419d360f284d5b57f529eff16e8c872b0e7b8bd1b4f66ab48ff9a8a  Zhang et al. - 2024 - ...spec.pdf
- J6FKWZ54 5e9e63727946051c5618d21eeeffc155b6fe88f65a637b6777b61dcbf931ed4e  Gaunt et al. - 2023 - ...linke.pdf
- K9TDF3JY 9af69d4d638ec144c2a4b1b1d501c939b0a840e1eccc7edb63a70fe5a40dc4b3  Burns et al. - 2022 - ...intracellular.pdf
- 6W3SI6A8 b0b7a80c91af0bf1c7a197bc93b5479e1d2b8caf45474f12663969224694ec59  Chen et al. - 2022 - ...pathogenesis.pdf
- PKCHYSMR f7d3c656cfda5590cc863f6b8406c0cf4bd1bb9b1059373b221de243eaee0496  Sreenivasan et al. - 2023 - ...hypot.pdf
- YUIJZ33I 11c0baf24057dd4b3d17a1f92ffeb7d4b44b2e1e9113b3d4fb05f6528072024f  pnas.2116797119.sapp.pdf (Burns SI; not read)
Parent links: I confirmed the Zotero parent for the Bhattacherjee, Fournier, Zhang and Gaunt attachments with get_children. For Burns, Chen and Sreenivasan I assigned the PDFs (K9TDF3JY, 6W3SI6A8, PKCHYSMR) to papers by the filename in storage only, not by a Zotero parentItem lookup.

3. TEXT EXTRACTION (~10:27; pdftotext at /usr/local/bin/pdftotext, version not recorded)
- Layout mode: pdftotext -layout "<pdf>" <scratch>/<attachmentkey>.txt for all 8 PDFs above. Two-column pages interleave in this mode, so I did not rely on it for reading.
- Raw mode: pdftotext "<pdf>" <scratch>/<attachmentkey>_r.txt for 6 PDFs (5KS3TSSZ, Q5YR85PS, 3RYVWBSY, J6FKWZ54, K9TDF3JY, 6W3SI6A8). I read from these. Sreenivasan and the Burns SI have only layout-mode files.
- Kept. Copies with SHA256SUMS.txt: /Users/Rachel/Documents/pavlab/paper_extraction_provenance/ on the laptop (20 files: the text files plus the GEO sample lists below). Originals were in the session scratchpad (temp dir; may be deleted).

4. PULLING NUMBERS
I read everything myself; no script extracted or computed a number. I located passages with grep -n -i -E on patterns (mitochondri|doublet|scrublet|DoubletFinder|nFeature|nGene|UMI|genes (per|detected)|[0-9],?[0-9]{3} (cells|nuclei)|cells (were|passed|remain)|retained|removed|excluded|low.quality|quality control|filter|GSE[0-9]+|accumbens|sham|samples), then read the surrounding lines with sed -n 'N,Mp'. GSE IDs per paper came from grep -o -E 'GSE[0-9]+' | sort -u over each layout text file (Bhattacherjee GSE124952; Fournier GSE199460; Zhang GSE180862 and GSE247339; Gaunt GSE214244, GSE223018, GSE223076; Sreenivasan GSE212068; Burns GSE185452-185455; Chen GSE181027). Arithmetic in the file was done by me by hand: e.g. PFC + striatum 8,997 + 14,690 = 23,687; 41,615 - 24,822 = 16,793; 54 - 12 - 1 = 41.

5. GEO CHECKS (all via curl to NCBI's text view, 2-3 s between calls; one earlier WebFetch of the HTML page returned only a reCAPTCHA, no data)
- GSE124952, series: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124952&targ=self&form=text&view=brief (~10:37; output filtered by grep for Series_* lines and not saved). Samples: same URL with &targ=gsm instead, saved 10:38:12 as gse124952_gsm.txt.
- GSE214244 &targ=gsm 10:38:26; GSE247339 10:38:31; GSE199460 10:38:44; GSE181021 10:38:48; GSE181027 10:38:52 (all &form=text&view=brief).
- Gemma checks (11:03-11:04): GET https://gemma2.msl.ubc.ca/rest/v2/datasets/GSE199460.2, then /datasets/48856/{samples,design,cellTypeAssignment,analyses/differential,singleCellDimension}, all anonymous. The curation preflight at 11:0x used Rachel's Gemma login from the keychain but wrote nothing.

6. NOT ACCESSED OR INFERRED
- Not accessed: all supplements (Gaunt Additional file 1 / Fig S3; Zhang Suppl Fig S1; Bhattacherjee Suppl Fig 1 and Suppl Data 1; Chen SI; Fournier eFigures); the Burns SI exists locally but was not searched. Sreenivasan was only searched for GSE IDs. The Burns, Chen, Sreenivasan PDF-to-paper links rest on filenames. I did not open the "developmental" subcollection or the second "mus musculus" collection.
- Inferred (labelled as such in the file): GSE181021.2 = PFC (from 8,997 matching your labeled count); Burns's unlabeled samples = the Context groups; Fournier .2 = CD31 set; Gaunt .1 = one region; Zhang split by tissue or timepoint. GEO later confirmed Gaunt .1 = EC (GSM6602011/12/15/16) and the Bhattacherjee "NAc" label is a GEO metadata error.
- Tool-output caveat: a few raw command outputs were truncated by my own cut/head limits (e.g. the RSA key line), but no number in the table comes from a truncated line.
