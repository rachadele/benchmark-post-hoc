# Mouse author OPC destinations by reference

We tabulated the labels given to author-labelled mouse OPCs (subclass, threshold 0) across all four mouse references, including the two Yao 2021 isocortex/hippocampus references (10x, SMART-Seq v4), which have no OPC label. We read the per-cell predictions used by ../opc_precision_recall (annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs) and grouped predictions as OPC, Oligodendrocyte, Neural progenitor (Neural stem cell) or other. We computed proportions per sample, averaged over samples within each study, then over the six studies with author OPCs; ranges are over study means. We never pooled cells across samples.

The scorer's map_valid_labels replaced predicted_subclass with predicted_family for author OPCs, because OPC also appears in the class and family columns of the mapping. OPC, Oligodendrocyte and Neural stem cell map to themselves at family level, and the script asserts that predicted_subclass equals predicted_family for every author OPC, so the four groups were unaffected.

opc_destinations_by_reference.py wrote by_reference_classifier.tsv, by_reference_study.tsv, deployed.tsv (scvi_rf, reference size 500), per_sample.tsv.gz and manifest.json.
