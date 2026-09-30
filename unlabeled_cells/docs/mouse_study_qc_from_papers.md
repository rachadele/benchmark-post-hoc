# Reported cell counts and QC, seven mouse studies

Source: PDFs in local Zotero storage, collection UHSIQ3MT (PDF text extracted with pdftotext).
Locations are given by section, figure or methods heading. Page numbers were not extracted.
Nothing here is from the web. "Not stated" means I found no statement in the main text; supplements were not read, except that Burns's SI and Fournier's eFigures are not in the PDFs.

## GSE124952 — Bhattacherjee 2019, Nat Commun (mouse PFC, saline vs cocaine)
1. Final: 24,822 cells = 9,195 non-neuronal + 15,627 neuronal (Results, first section). By group: 11,886 saline + 12,936 cocaine (Methods; Results on cocaine, Suppl. Fig 9a,b). Matrix before clustering and manual double-droplet removal: 20,718 genes x 27,702 cells (Methods).
2. QC (Methods, "initial quality control"):
   - min genes: >=800 (non-neuronal), >=1,500 (neuronal)
   - min UMI: no threshold
   - max mito: 10%
   - doublets: cells above the 99th percentile of gene count (4,766 genes) removed, then manual assessment of double droplets after clustering. No doublet tool.
   - mito and ribosomal genes removed from the matrix
   - clusters removed: none stated
3. Per-sample counts: not in main text. 12 samples; Suppl. Fig 1c,d show per-sample detail (not read).
4. Subset: no sign of a labeled subset. The paper covers 8 major clusters (Fig 1b). The Gemma total of 41,615 is 16,793 more than the 24,822 retained. Some of the GSE likely holds other samples or pre-filter barcodes.

## GSE181021.2 — Chen 2022, Sci Adv (Setd1a+/-)
The paper cites the series as GSE181027 (Data availability), not GSE181021.
1. PFC: 8,997 cells = 5,303 WT + 3,694 Setd1a+/- (Results, first section; Fig 1A). This equals the 8,997 labeled on disk, so .2 is likely the PFC split. Striatum: 14,690 cells = 8,400 WT + 6,290 Setd1a+/- (Results, striatum section; Fig 2A). The 21,749 total on disk matches neither PFC alone nor PFC + striatum (23,687).
2. QC (Methods, Seurat v3.2.0):
   - genes expressed in >=3 cells kept
   - min genes: >=800
   - max mito: 10%
   - min UMI: no threshold
   - doublet method: not stated
   - removed clusters: none stated
3. Per-sample counts: two replicates per genotype, each from two animals. Only pooled WT/mutant totals are given in the main text.
4. Subset: labels cover all eight PFC clusters (excitatory, inhibitory, glia). No subset-only labeling.

## GSE185454 — Burns 2022, PNAS (HDACi, fear conditioning; snRNA-seq)
GEO superseries GSE185455 includes GSE185452, GSE185453 and GSE185454.
1. Final: 15,339 nuclei in 30 clusters, 10 cell types, 24,271 genes (Results, Fig 3A). Design: HDACi-CFC vs VEH-CFC, n=2 biological replicates per group (Fig 3 legend); hippocampi from five mice pooled per replicate (Methods, snRNA-seq). The paper says the main comparison is HDACi-CFC vs VEH-CFC, with HDACi-Context vs VEH-Context in SI Fig S8. The 14,781 labeled on disk is close to 15,339 but not equal.
2. QC (Methods, snRNA-seq analysis): CellRanger v3.0.1 with expect-cells=4,000; Seurat v4.0.3 QC metrics; DoubletFinder to remove doublets; SCTransform. Numeric thresholds for min genes, min UMI and max mito: not stated. Removed clusters: none stated.
3. Per-sample counts: not stated.
4. Subset: the main text says the analysis "focused primarily" on HDACi-CFC vs VEH-CFC. That fits the two unlabeled samples being the Context (non-CFC) groups. The text does not say this directly. Six samples = presumably 3 groups x 2 replicates.

## GSE199460.2 — Fournier 2023, Neurol Neuroimmunol Neuroinflamm (EAE brain, 10x)
1. Whole-brain (non-enriched) cells: 26,821 = 9,728 control (CTL1 5,063; CTL2 2,989; CTL3 1,676) + 17,093 EAE (EAE1 4,847; EAE2 5,665; EAE3 6,581) (Results, first section). CD31-enriched data: 28,573 ECs (CTL1 4,457; CTL2 8,949; CTL3 7,342; EAE1 3,852; EAE2 3,020) (Results, CD31 section; eFigure 4A,B).
2. QC: mito >25% removed; fewer than 750 or more than 5,500 genes removed (Results, first section). Min UMI: not stated. Doublet method: not stated. Removed: immune cells dropped so only ECs remain for the arteriovenous analysis (Discussion).
3. Per-sample counts after filtering: yes (above). Before filtering: not stated.
4. Subset: yes. Paper labels include 18 clusters in the whole-brain set, but arteriovenous subtypes (arterial, venous, capillary, interferon ECs) are annotated only for ECs from the CD31 set. The CD31 set has 5 samples, whereas the whole-brain set has 6. The 283 labeled cells on disk do not match 28,573 ECs. The .2 split may cover different samples or a tiny subset. I can't tell which from the paper.

## GSE214244.1 — Gaunt 2023, J Neuroinflammation (App KI, snRNA-seq; EC and DCN)
Series note: SuperSeries GSE223076; GSE214244 is the snRNA-seq data (Availability).
1. Final: 83,332 nuclei after filtering, average 20,833 per condition (Results, snRNAseq section). Design: 2 WT + 2 App KI x 2 regions (EC, DCN) = 8 samples.
2. QC (Methods, snRNAseq processing; Seurat v4.1, CellRanger v3.1.0):
   - max mito: 5%
   - low-count, low-feature, high-mito clusters removed
   - doublets: DoubletFinder v2.0.3 (45 PCs, pN=0.25, sct=FALSE)
   - further filtering by marker genes and DoubletFinder on subclusters
   - min genes, min UMI: not stated (only "<500 UMIs" for an ambient-RNA empty-droplet step)
3. Per-sample counts: Additional file 1, Fig S3 "snRNAseq breakdown" (not read).
4. Subset: the paper's 83,332 exceeds both the 45,247 total and the 30,113 labeled on disk. The ".1" split probably holds one region (EC or DCN) or part of the 8 samples. The paper doesn't say which.

## GSE247339.1 and .2 — Zhang 2024, BBA Mol Basis Dis (T4 after mTBI; Drop-seq)
Paper also deposits GSE180862 (Availability section).
1. Final: 133,523 cells passed QC across 54 samples (hippocampus + frontal cortex; sham, mTBI, mTBI+T4; 24 h, 7 d, 21 d; n=3/group/tissue). One 21-day T4 cortex sample failed QC and was removed (Results 3.1; Methods 2.4). Per-region, per-sample counts: not stated in main text (Suppl Fig S1).
2. QC (Methods 2.4):
   - cells kept: 200-3,000 genes, >=300 transcripts, <15% mito
   - doublet method: not stated
   - removed clusters: none stated
3. Per-sample counts: Suppl Fig S1 (not read).
4. Subset: the paper's 133,523 is smaller than 175,606 (.1) or 140,868 (.2) alone on disk. Disk numbers likely include pre-QC barcodes. The split is most likely by tissue or by timepoint. The paper doesn't say which.

## Other papers in the collection
Sreenivasan 2023 cites GSE212068. Not in the list of seven.
