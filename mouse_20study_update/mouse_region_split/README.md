# Mouse benchmark with region-matched references

## Methods

We reran the 20-study mouse benchmark (211 samples; sizes 50, 100, 500) with annotation-benchmark 4918778, adding cortex and hippocampus versions of the aggregated, 10x and SMART-Seq v4 references (census `tissue`). Each sample was assigned a region from its metadata (validation/sample_region_assignment.tsv) and compared on the reference of its own region. Checks are in validation/README.md.

## Results

At size 500 and threshold 0, the proportion of cortical excitatory cells called hippocampal by the scVI random forest decreased from 0.24 to 0.04 (hippocampal_confusion_summary.tsv). Subclass macro F1 over labels scored in all three branches increased by 0.02 (f1_common_labels_summary.tsv). The all-label values in f1_summary.tsv are inflated for hippocampal samples, because the hippocampus references lack four types.

This folder makes no figures. REPORT.md gives summary tables over sizes 50, 100 and 500 (f1_common_labels_by_size_summary.tsv) and one figure copied from evaluation_summary.nf (eval_summary_figures/).

Scripts: compare_f1.py, f1_common_labels.py, f1_common_labels_by_size.py, hippocampal_confusion.py, make_manifest.py. Draft text: note10_draft.md.
