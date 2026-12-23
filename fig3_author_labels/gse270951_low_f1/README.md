# GSE270951 low macro F1

We rescored the predictions for GSE270951.1 and GSE270951.3 (ref_500, cutoff 0) per sample, then per study (`diagnose_gse270951.py`). The relabel map covered every cell (`t1_*`). Genes and counts matched GSE162079 (`t2_query_compatibility.tsv`). L5 ET made up 64 to 98% of each sample. With the whole-cortex reference, scVI kNN and RF called 64 to 80% of L5 ET cells SUB-ProS, while Seurat called 96% correctly (`t3_confusion_study_mean_whole_cortex.tsv`). Seurat still scored low because macro F1 averaged over 6 to 13 true types per sample, mostly singletons.
