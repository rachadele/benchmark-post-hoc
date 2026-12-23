# Candidate samples for the untested cases of the 10x unfiltered-detection rule (Gemma issue #1704)

## Aim
Gemma calls a 10x sample unfiltered when more than 0.2 of its barcodes have under 500 UMIs. Two cases were untested: (1) a filtered sample with median UMI under 500 and no upstream UMI floor, and (2) an unfiltered sample with a proportion between 0.2 and 0.45. We searched the query data on disk for both.

## Methods
`low_depth_candidates.py` read every barcode of the Gemma MEX exports in `get_gemma_data.nf` (20 human and 7 mouse benchmark studies, plus 13 mouse studies downloaded on 2026-12-17 that are not in the benchmark; 1,574 samples). Per sample it recorded the barcode count, median and quantiles of UMI, the proportion of barcodes under 500 UMIs and the proportion carrying a Gemma cell-type label (`per_sample.tsv`, gitignored). Study values were medians over samples (`per_study.tsv`). Where Gemma's GEO download folder held the same GSM, we counted the deposited barcodes, and for the two raw deposits (GSE181021, GSE269482) `geo_raw_deposits.py` computed the same statistics on the deposit (`geo_raw_deposits.tsv`). `candidates.py` listed studies with any sample meeting case 1 (`candidates.tsv`). Assay and filtering were taken from GEO text (five records, saved in `geo_text/`) and from `unlabeled_cells/qc_mask_overlap/assets/paper_qc_thresholds.tsv`. Values for the 986 samples shared with `filtered_input_detection/per_sample.tsv` agreed exactly. MSSM_Cohort is in `study_names_human.txt` but has no MEX on disk.

## Results
Five studies had samples that met case 1 (`candidates.tsv`). GSE280524 (mouse hippocampus, 10x v3 snRNA, hashtag-pooled; not in the benchmark) fits it best. The depositor filtered each GSM (GEO states a 350-gene floor), two of four samples had median UMI under 500 (447, 488), and sample minima ranged from 177 to 414 UMIs. Three samples exceeded 0.2. GSE144136 (human DLPFC, 10x v2 snRNA, author-filtered) had a median proportion of 0.235; 19 of 34 samples exceeded 0.2 and two had median UMI under 500. Its UMI minima (295 to 330) indicate an author floor below 500. Two Mathys-2023 samples (0.35) and one GSE157827 sample (0.26) also exceeded 0.2 while filtered upstream. GSE247339.1 and .2 had median UMI of 164 and 298 and proportions of 0.47 to 0.87, but the assay was Drop-seq, and the deposit kept barcodes down to ~12 UMIs, below the authors' 300-UMI cell floor; it is therefore partly filtered and not a 10x test.

No case 2 sample was found. Every Gemma export was already cell-called; for the two raw deposits Gemma kept under 1% of barcodes, and the deposits themselves had proportions of 0.98 to 1.00. One GSE214244.1 sample (EC.APP.2) had an empty matrix (12,803 barcodes, all zero UMI) and was excluded.

## Conclusion
GSE280524 and GSE144136 can test case 1 with 10x data. We found no on-disk sample for case 2.
