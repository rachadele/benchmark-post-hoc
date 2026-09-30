# Reported cell counts and QC, seven mouse studies

Read from the paper PDFs in Zotero collection UHSIQ3MT (main text only, no supplements, no web). "–" means not stated. Disk labeled counts come from `results/paper_counts/paper_vs_disk.tsv`.

| Study | Paper | Final cells (paper) | Labeled on disk | Paper and Gemma match? | Min genes | Max genes | Min UMIs | Max mito | Doublets | Notes |
|---|---|---|---|---|---|---|---|---|---|---|
| GSE124952 | Bhattacherjee 2019, Nat Commun | 24,822 (11,886 saline, 12,936 cocaine) | 33,659 | No, disk is 36% higher | 800 non-neuronal, 1,500 neuronal | 4,766 (99th pct) | none | 10% | manual, after clustering | 27,702 cells before clustering. Disk has more labeled cells than the paper reports. |
| GSE181021.2 | Chen 2022, Sci Adv | 8,997 PFC (5,303 WT, 3,694 Setd1a+/-) | 8,997 | Yes, exact | 800 | – | none | 10% | – | Exact match, so .2 is the PFC split. Striatum (14,690) is separate. Paper cites GSE181027. |
| GSE185454 | Burns 2022, PNAS | 15,339 nuclei | 14,781 | Close, disk is 4% lower | – | – | – | – | DoubletFinder | Main analysis is HDACi-CFC vs VEH-CFC. The two unlabeled samples are probably the Context groups (not stated). |
| GSE199460.2 | Fournier 2023, Neurol Neuroimmunol Neuroinflamm | 28,573 ECs, CD31-enriched, 5 samples | 283 | No, about 1% of the paper count | 750 | 5,500 | – | 25% | – | The whole-brain set (26,821 cells, 6 samples) is separate. Subtype labels exist only for ECs. 283 matches neither set. |
| GSE214244.1 | Gaunt 2023, J Neuroinflammation | 83,332 nuclei, 8 samples (EC and DCN) | 30,113 | Unclear: the paper pools both regions, so the split can't be compared | – | – | – | 5% | DoubletFinder v2.0.3 | Low-quality clusters removed. .1 probably holds one region. Per-sample counts are in Fig S3 (not read). |
| GSE247339.1/.2 | Zhang 2024, BBA Mol Basis Dis | 133,523 across 54 samples (both splits) | 48,639 / 44,752 | Unclear: the splits together are 70% of the paper's total, and the paper pools them | 200 | 3,000 | 300 | 15% | – | Drop-seq. One sample failed QC. The split is probably by tissue or timepoint (not stated). |

The paper gene minimums line up with the floors that separate unlabeled cells in `results/threshold_sweep/`: 200 for GSE247339 and 800 for GSE181021 (750 in the sweep).
