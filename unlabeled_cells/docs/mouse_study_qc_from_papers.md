# Reported cell counts and QC, seven mouse studies

Read from the paper PDFs in Zotero collection UHSIQ3MT (main text only, no supplements, no web). "–" means not stated. Disk labeled counts come from `results/paper_counts/paper_vs_disk.tsv`.

| Study | Paper | Final cells (paper) | Labeled on disk | Paper and Gemma match? | Min genes | Max genes | Min UMIs | Max mito | Doublets | Notes |
|---|---|---|---|---|---|---|---|---|---|---|
| GSE124952 | Bhattacherjee 2019, Nat Commun | 24,822 (11,886 saline, 12,936 cocaine) | 33,659 | No (disk +36%) | 800 non-neuronal, 1,500 neuronal | 4,766 (99th pct) | none | 10% | manual, after clustering | 27,702 before clustering |
| GSE181021.2 | Chen 2022, Sci Adv | 8,997 PFC (5,303 WT, 3,694 Setd1a+/-) | 8,997 | Yes, exact | 800 | – | none | 10% | – | .2 = PFC; cites GSE181027 |
| GSE185454 | Burns 2022, PNAS | 15,339 nuclei | 14,781 | Close (disk −4%) | – | – | – | – | DoubletFinder | Unlabeled samples likely Context groups |
| GSE199460.2 | Fournier 2023, Neurol Neuroimmunol Neuroinflamm | 28,573 ECs, CD31-enriched, 5 samples | 283 | No (disk ~1%) | 750 | 5,500 | – | 25% | – | Labels are EC-only |
| GSE214244.1 | Gaunt 2023, J Neuroinflammation | 83,332 nuclei, 8 samples (EC and DCN) | 30,113 | Unclear (paper pools regions) | – | – | – | 5% | DoubletFinder v2.0.3 | .1 likely one region |
| GSE247339.1/.2 | Zhang 2024, BBA Mol Basis Dis | 133,523 across 54 samples (both splits) | 48,639 / 44,752 | Unclear (splits sum to 70%) | 200 | 3,000 | 300 | 15% | – | Drop-seq; split basis not stated |

The paper gene minimums line up with the floors that separate unlabeled cells in `results/threshold_sweep/`: 200 for GSE247339 and 800 for GSE181021 (750 in the sweep).
