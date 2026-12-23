# Draft replacement text, hippocampal labels in non-hippocampal mouse cells

The brief named Supplementary Note 4. The hippocampal text is now Supplementary Note 10 in /space/grp/rschwartz/rschwartz/sc-manuscript/supplement.md, so this draft is written for Note 10. Every number is from /space/grp/rschwartz/rschwartz/benchmark-post-hoc/mouse_region_split/ (file named in brackets).

## Results paragraph

To test whether these errors came from the hippocampal types in the references, we split each isocortex and hippocampus reference and the aggregated reference by dissection region and annotated each sample with the reference of its own region (Supplementary Methods). With the cortical reference at 500 cells per type and a threshold of 0, the scVI random forest called a mean of 4% of cortical excitatory neurons hippocampal across ten cortical studies, compared with 24% with the unsplit reference [hippocampal_confusion_summary.tsv]. The corresponding values for scVI kNN were 15% and 42%, whereas Seurat made these errors in at most 1% of cells with either reference. The change was largest in the two somatosensory studies of layer 5 extratelencephalic neurons (GSE270951.1 and GSE270951.3). In GSE270951.1, the random forest assigned 69% of these neurons to SUB-ProS with the unsplit reference and none with the cortical reference, and 65% were labeled L5 ET compared with 10% [subclass_confusion_per_study_size500_cutoff0.tsv.gz]. Where the predicted subclass was recorded, the remaining hippocampal calls were CA2-IG-FC, a type that the taxonomy also samples from cortical dissections.

The reverse error did not improve. With the hippocampal reference, the random forest called 28% of hippocampal excitatory neurons cortical in three hippocampal studies, compared with 22% with the unsplit reference (kNN 30% and 15%; Seurat 16% and 10%) [hippocampal_confusion_summary.tsv]. This likely reflects the entorhinal and subicular dissections, which contribute cortical types to the hippocampal reference.

Region matching increased subclass macro F1 only slightly. Over the labels scored with both references, the mean over 19 studies increased by 0.02 for the random forest, 0.03 for kNN and 0.01 for Seurat [f1_common_labels_summary.tsv]. F1 decreased in two hippocampal studies (GSE280524 and GSE287769) [f1_common_labels_per_study.tsv]. In addition, the aggregated hippocampal reference lacks OPCs, pericytes, macrophages and neural stem cells, which come only from the motor cortex atlas [validation/reference_absent_or_tiny_types.tsv]. These results suggest that region-matched references remove most hippocampal labels from cortical samples but are not sufficient for hippocampal samples.

## Supplementary Methods sentences

References were split by the census `tissue` field. Cells from hippocampal formation, subicular complex and entorhinal cortex (including lateral and medial) formed the hippocampal reference, and all other tissues formed the cortical reference. The motor cortex atlas was left unsplit. Reference cells were subsampled per type with a seed fixed for each type. Each sample was assigned to a region from the region, tissue and BioSource fields of its metadata. Five samples of GSE199460.2, described only as brain, were left out. Errors were counted per sample and averaged per study and then over studies.

## Notes for the author

Existing sentences in Note 10 that these results affect are listed in /space/grp/rschwartz/rschwartz/benchmark-post-hoc/mouse_region_split/REPORT.md. We did not edit the manuscript.
