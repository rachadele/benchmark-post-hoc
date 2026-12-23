# Relabel marker check: GSE174332 and GSE180928.1

We repeated the GSE144136 check (`../gse144136_labels/`) on GSE174332 (ALS/FTLD, primary motor cortex) and GSE180928.1 (cingulate cortex). No relabel map was changed and nothing was rescored.

## Methods

`check_study.py <STUDY>` read the relabel file, the deposited Gemma h5ads and the scvi_rf predictions against the whole cortex reference (census 2024-07-01, ref_500, cutoff 0). Per author cluster it reported the relabel file:line, cells deposited and in the benchmark subsample, the top two predicted subclasses (share per sample, then the mean over samples), the mean per-sample F1 of the mapped subclass, and the detection fraction and mean log1p(counts per 10,000) of 13 markers per sample (at least three cells), then the mean over samples. We compared marker profiles against the SEA-AD MTG author-release profile in `../gse144136_labels/markers_reference.tsv`. Outputs sit in `GSE174332/` and `GSE180928.1/` (`mapping_table.tsv`, `markers_*.tsv`, `prediction_shares_long.tsv`, `f1_whole_cortex_scvi_rf.tsv`, `manifest.json`); `manifest.json` here merges the two.

## Results

In GSE174332, Ex.L5 (line 5) and Ex.L5_L6 (line 16) had the L5 IT profile (RORB 96 and 100%, FOXP2 90 and 97%, POU3F1 5 and 1%) and went 99 to 100% to IT. Ex.L5b_UMN_PT (line 7) carried ET markers (FEZF2 61%, POU3F1 73%, LRATD2 40%) and fit L5 ET. Ex.L5b_UMN_CT (line 8) had the NP profile (HTR2C 90%, POU3F1 0%) and went 100% to L5/6 NP. In GSE180928.1, Glut_SEMA3E and Glut_THEMIS (lines 31 and 32) lacked ET markers (FEZF2, POU3F1, LRATD2 at or below 1%). Ependymal_1 and Ependymal_2 (lines 39 and 40) map to Vascular, which contradicts the name.
