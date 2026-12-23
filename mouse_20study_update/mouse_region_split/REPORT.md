# Region-matched mouse references: benchmark and validation

## Methods

We reran the 20-study mouse benchmark (211 samples) at 50, 100 and 500 reference cells per subclass with annotation-benchmark 4918778. The predict and score chain passed (6,330 sets per size). Validation found two failures and five smaller issues (validation/README.md).

We tested ten references at each size (Table 1). Each sample was assigned a region from its metadata (validation/sample_region_assignment.tsv). The deployed references for a sample were the region versions of whole cortex, Yao 10x and Yao SMART-Seq v4 for its own region, plus MOp for cortical samples. We compared two branches of whole cortex from the same run: the unsplit branch (one whole cortex reference for every sample) and the region-matched branch (the whole cortex version for the sample's region). Truth labels were author labels. We excluded GSE199460.2 (five samples described only as brain; validation/unassignable_samples.tsv), so all F1 and confusion values cover 19 studies. For GSE267545.1 the region column was overridden from tissue and sample name (validation/region_overrides.tsv).

All values were computed per sample, averaged per study, then averaged over studies; cells were never pooled. Macro F1 is over the subclass labels scored by both branches and the previous run (f1_common_labels.py), because the hippocampus references lack OPC, pericyte, macrophage and neural stem cells. f1_common_labels_by_size.py repeats that definition at sizes 50 and 100, because f1_common_labels_summary.tsv covers size 500 only; it asserts that size 500 matches f1_common_labels_per_study.tsv.

Table 1. References, all sizes. Cells summed over subclasses (reference_cell_totals.tsv, from validation/reference_subclass_counts.tsv). Yao datasets are "Single-cell RNA-seq for all cortical & hippocampal regions"; whole cortex pools MOp and both Yao datasets.

| Reference | Source dataset | Cells at 50 / 100 / 500 | Deployed for |
|---|---|---|---|
| MOp | Integrated atlas of mouse primary motor cortex | 1,013 / 1,918 / 8,864 | cortex |
| Yao 10x | Yao 10x | 1,150 / 2,300 / 10,545 | none |
| Yao 10x cortex | Yao 10x | 966 / 1,916 / 8,202 | cortex |
| Yao 10x hippocampus | Yao 10x | 1,112 / 2,112 / 8,815 | hippocampus |
| Yao SMART-Seq v4 | Yao SMART-Seq v4 | 1,107 / 2,157 / 8,442 | none |
| Yao SMART-Seq v4 cortex | Yao SMART-Seq v4 | 889 / 1,739 / 6,593 | cortex |
| Yao SMART-Seq v4 hippocampus | Yao SMART-Seq v4 | 807 / 1,477 / 5,945 | hippocampus |
| Whole cortex (unsplit branch) | all three | 1,350 / 2,700 / 12,880 | none |
| Whole cortex cortex | all three | 1,167 / 2,317 / 10,563 | cortex |
| Whole cortex hippocampus | all three | 1,116 / 2,116 / 8,871 | hippocampus |

## Results

Region matching removed most hippocampal calls in cortical samples (Table 3). With the scVI random forest (RF) at size 500, the proportion of cortical excitatory cells called hippocampal decreased from 0.24 to 0.04 across ten cortical studies. In contrast, hippocampal cells called cortical increased from 0.22 to 0.28 across three hippocampal studies, mostly in GSE280524 (hippocampal_confusion_per_study.tsv).

Region matching increased common-label macro F1 for most groups, classifiers and sizes (f1_common_labels_summary.tsv). Over all 19 studies at size 500 the gain was 0.02 for the RF, 0.03 for kNN and 0.01 for Seurat. Seurat gained most at size 50 (0.08). The RF decreased slightly in hippocampus studies at sizes 50 and 100. F1 decreased in GSE280524 with all three classifiers and in GSE287769 with both scVI classifiers (f1_common_labels_per_study.tsv). Macro F1 over all labels overstated the hippocampal gain (Table 2), because the region-matched branch scored fewer labels there.

Table 2. Subclass macro F1 over all labels vs. common labels, unsplit / region-matched branch. Whole cortex, size 500, cutoff 0, each classifier. Sources: f1_summary.tsv (reference_family aggregated), f1_common_labels_summary.tsv.

| Study group (n) | Classifier | All labels | Common labels |
|---|---|---|---|
| cortex studies (11) | scVI RF | 0.67 / 0.69 | 0.67 / 0.69 |
| cortex studies (11) | scVI kNN | 0.66 / 0.70 | 0.66 / 0.70 |
| cortex studies (11) | Seurat | 0.76 / 0.78 | 0.76 / 0.78 |
| hippocampus studies (7) | scVI RF | 0.66 / 0.74 | 0.72 / 0.74 |
| hippocampus studies (7) | scVI kNN | 0.68 / 0.73 | 0.71 / 0.73 |
| hippocampus studies (7) | Seurat | 0.76 / 0.84 | 0.84 / 0.84 |

Table 3. Proportion of excitatory cells assigned to the other region's family, before (previous run and unsplit branch) and after (region-matched branch). Whole cortex, cutoff 0, sizes 100 and 500 (hippocampal_confusion.py computed no size 50), each classifier. Source: hippocampal_confusion_summary.tsv.

| Direction (studies, samples) | Size | Classifier | Previous run, unsplit | Unsplit | Region-matched |
|---|---|---|---|---|---|
| cortical called hippocampal (10, 128) | 100 | scVI RF | 0.24 | 0.27 | 0.09 |
| cortical called hippocampal (10, 128) | 100 | scVI kNN | 0.55 | 0.54 | 0.31 |
| cortical called hippocampal (10, 128) | 100 | Seurat | 0.01 | 0.01 | 0.00 |
| cortical called hippocampal (10, 128) | 500 | scVI RF | 0.23 | 0.24 | 0.04 |
| cortical called hippocampal (10, 128) | 500 | scVI kNN | 0.41 | 0.41 | 0.14 |
| cortical called hippocampal (10, 128) | 500 | Seurat | 0.01 | 0.01 | 0.00 |
| hippocampal called cortical (3, 12) | 100 | scVI RF | 0.21 | 0.27 | 0.27 |
| hippocampal called cortical (3, 12) | 100 | scVI kNN | 0.11 | 0.13 | 0.27 |
| hippocampal called cortical (3, 12) | 100 | Seurat | 0.09 | 0.09 | 0.16 |
| hippocampal called cortical (3, 12) | 500 | scVI RF | 0.24 | 0.22 | 0.28 |
| hippocampal called cortical (3, 12) | 500 | scVI kNN | 0.13 | 0.15 | 0.30 |
| hippocampal called cortical (3, 12) | 500 | Seurat | 0.10 | 0.10 | 0.16 |

## evaluation_summary.nf figure

Only one output folder exists, /space/grp/rschwartz/rschwartz/evaluation_summary.nf/2024-07-01/mus_musculus_region_split_refs_20studies_cap100_2026-12-18/100/dataset_id/SCT/gap_false/. Its tables cover reference sizes 50, 100 and 500. We kept one of its 16 PNGs. The cutoff plots pool every reference, size and sample into one line per label and do not separate the branches; the all-cutoff ranking was too dense to read.

![](eval_summary_figures/config_ranking_subclass_cutoff0_size100.png)

Figure 1. Configurations ranked by subclass macro F1, size 100, cutoff 0, all three classifiers, all ten references, 19 studies (copied from config_ranking/subclass_cutoff_0/fig_config_ranking.png; values in eval_summary_figures/config_ranking_subclass_cutoff0_size100.tsv). Panel A orders configurations by mean macro F1 over studies with 95% bootstrap intervals; a black ring marks those indistinguishable from the best. Panel B shows the effect of each method and reference relative to the average configuration. Each reference was applied to every sample, so this figure does not show region matching. WC is unsplit whole cortex, WCRC and WCRH its cortex and hippocampus versions, SRFACHR1 Yao 10x, SRFACHRSV Yao SMART-Seq v4 (suffix RC or RH for region), AITAEAOMPMCCT MOp. Seurat with Yao 10x ranked first (0.80); Yao SMART-Seq v4 hippocampus ranked last for every classifier.

## Notes

Note 10 sentences affected: "a mean of 6% of cortical excitatory neurons called hippocampal and 5% of hippocampal excitatory neurons called cortical" (ten cortical studies now give 0.24 unsplit); the four-study list; "three mouse references include hippocampal types".

Scripts: compare_f1.py, f1_common_labels.py, f1_common_labels_by_size.py, hippocampal_confusion.py, make_manifest.py, and three in validation/. Word count excludes tables and captions.
