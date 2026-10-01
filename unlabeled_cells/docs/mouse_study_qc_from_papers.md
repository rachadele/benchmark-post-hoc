# Reported cell counts and QC, seven mouse studies

Read from the paper PDFs in Zotero collection UHSIQ3MT (main text only; no supplement was read. Burns's SI is in local Zotero storage but was not searched, and the other supplements are not in storage), plus the GEO series record for GSE124952. "–" means not stated. Disk labeled counts come from `results/gemma_qc/paper_counts/paper_vs_disk.tsv`, and split contents (region, age, condition) from `results/gemma_qc/paper_counts/split_group_counts.tsv`.

| Study | Paper | Final cells (paper) | Labeled on disk | Paper and Gemma match? | Min genes | Max genes | Min UMIs | Max mito | Doublets | Notes |
|---|---|---|---|---|---|---|---|---|---|---|
| GSE124952 | Bhattacherjee 2019, Nat Commun | 24,822 (11,886 saline, 12,936 cocaine) | 33,659 | Close once 3 P21 samples are dropped: 23,127 adult labeled vs 24,822 (disk −7%) | 800 non-neuronal, 1,500 neuronal | 4,766 (99th pct) | none | 10% | manual, after clustering | Gemma adds 3 P21 samples (10,532 labeled) not in the paper. All 15 GEO samples are PFC. Gemma's "nucleus accumbens" comes from a wrong "tissue: NAc" field in GEO |
| GSE181021.2 | Chen 2022, Sci Adv | 8,997 PFC (5,303 WT, 3,694 Setd1a+/-) | 8,997 | Yes, exact | 800 | – | none | 10% | – | .2 = PFC; cites GSE181027 |
| GSE185454 | Burns 2022, PNAS | 15,339 nuclei | 14,781 | Close (disk −4%) | – | – | – | – | DoubletFinder | Unlabeled samples are the Context groups (Gemma metadata) |
| GSE199460.2 | Fournier 2023, Neurol Neuroimmunol Neuroinflamm | 28,573 ECs, CD31-enriched, 5 samples | 283 in Gemma; 27,920 after fix | No in Gemma; after the local fix, 27,920 vs 28,573 (−2%) | 750 | 5,500 | – | 25% | – | Gemma's 283 labels are chance collisions from swapped sample names. The GEO table (27,920 ECs) matches by barcode; condition is swapped for 1161378/1161382 (`/space/grp/rschwartz/rschwartz/gemma-curation-agents/runs/GemmaCuration-651_GSE199460/results/gse199460/`) |
| GSE214244.1 | Gaunt 2023, J Neuroinflammation | 83,332 nuclei, 8 samples (EC and DCN) | 30,113 | Can't compare: the paper pools EC and DCN; .1 is EC only | – | – | – | 5% | DoubletFinder v2.0.3 | .1 = entorhinal cortex (40,769 labeled incl. the all-zero sample). Paper gives no EC-only count |
| GSE247339.1/.2 | Zhang 2024, BBA Mol Basis Dis | 133,523 across 54 samples (both splits) | 48,639 / 44,752 | Can't compare: the paper pools both tissues, and its 12 sham 24h/7d samples are in GSE180862 (Arneson 2022), not GSE247339 | 200 | 3,000 | 300 | 15% | – | Drop-seq. .1 = hippocampus, .2 = cortex. Sham 24h/7d are reused from GSE180862 (GSM5473764-69, 80-87), so GSE247339 holds 41 of 54 samples. Sham 21d rep2/rep3 in each tissue were mixed up in GEO; the corrected ground truth (2026-09-02) leaves them unlabeled, and our analyses exclude them |

The paper gene minimums line up with the floors that separate unlabeled cells in `results/gemma_qc/threshold_sweep/`: 200 for GSE247339 and 800 for GSE181021 (750 in the sweep).

## How this document was made (not fully reproducible)

This table was not produced by code in this repo, and it cannot be regenerated from it.

- **Paper numbers**: on 2026-09-30, a separate Claude Code session on Rachel's laptop (reached over Remote Control) read the main-text PDFs from local Zotero storage, collection UHSIQ3MT, using `pdftotext`. It wrote `/Users/Rachel/Documents/pavlab/mouse_study_qc_from_papers.md` on the laptop. That file was copied here word for word (commit 5b7a9da) and later condensed into this table by hand. The laptop session's step-by-step record (Zotero item keys, PDF sha256s, pdftotext commands, grep patterns, GEO URLs) is in `docs/paper_extraction_provenance.md`. The PDFs are not in this repo, and no script records the extraction. Numbers were read by an LLM from PDF text, not parsed.
- **Supplements**: none was read. Burns's SI PDF is in local Zotero storage (attachment YUIJZ33I) but was not searched. Fournier's eFigures and the Gaunt, Zhang, Bhattacherjee and Chen supplements are not in local storage, so per-sample counts that exist only in supplements (Gaunt Fig S3, Zhang Suppl Fig S1, Bhattacherjee Suppl Fig 1) are missing.
- **GEO lookups**: the laptop session checked the GEO sample lists for GSE124952, GSE247339, GSE214244, GSE199460 and GSE181021/GSE181027 (a few text-view queries). On the server, subagents found the GSE180862 sham samples and the GSE199460 annotation files. These lookups were not scripted.
- **Disk-side numbers** (labeled counts, split contents, paper vs disk) come from `main.nf` outputs: `results/gemma_qc/paper_counts/paper_vs_disk.tsv` and `split_group_counts.tsv`. `assets/paper_reported_counts.tsv` holds the paper numbers used there, transcribed from this table.

To check a value, open the cited paper section. Treat this table as curated notes, not a pipeline output.

