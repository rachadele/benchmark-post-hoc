# Lower annotation F1 in CMC schizophrenia cases

## Aim

We investigated why per-sample subclass macro F1 was lower in CMC cases (n = 47) than controls (n = 53) (`../condition_effects_all_configs`).

## Methods

We used existing per-cell predictions (100 scored cells per sample) for three classifiers at the aggregated reference, 500 cells per type and cutoff 0. Recomputed macro F1 matched all 300 published values. Metrics were computed per sample and compared with Wilcoxon rank-sum tests, with Benjamini-Hochberg adjustment. The macro F1 gap was split into parts due to F1 within types and to which types were present. Depth was the mean log2 UMI count relative to the cell type mean.

Linear models (HC3 errors) used the 88 samples with PMI and pH. The donor model held depth, % mitochondrial UMIs, age, sex, PMI, pH and European ancestry; the last model added number of types, types with at most two cells, and % neurons. Two implausible pH values were set to missing. RIN was missing for every sample. All samples came from one brain bank (MSSM) without recorded processing batch.

## Results

Cases had two to three more errors per 100 cells (accuracy 0.94-0.95 vs. 0.97; `overall_metrics.tsv`). Differences within types made up 79-89% of the macro F1 gap (`report_numbers.json`). No single type explained it: removing any one type left most of the gap (`leave_one_type_out.tsv`), and no type's F1 differed after adjustment (`celltype_tests.tsv`). L6 CT contributed most. Errors increased mainly between related types, such as L6 CT called L6b and L2/3-6 IT called deep layer non-IT, although no single confusion was significant after adjustment (`confusions.tsv`). Types with few cells enlarged the gap, which was 0.02 when limited to types with at least five cells.

Composition, depth and % mitochondrial UMIs did not differ significantly (`composition_tests.tsv`, `covariate_tests.tsv`, `depth_within_type.tsv`). Greater depth predicted higher F1, but adjusting for it removed only 13-20% of the gap. PMI was longer in cases (mean 28 vs. 15 h). It did not correlate with F1 within controls, and adjusting for it removed 9-21% (`pmi_strata.tsv`). With the donor model the difference remained for both scVI classifiers; the Seurat interval included zero. With composition added, only scVI kNN excluded zero for macro F1, but accuracy remained lower with all three (`linear_models_depth.tsv`).

Mean confidence was slightly lower in cases (not significant after adjustment; `confidence_tests.tsv`). All three classifiers agreed on a label other than the author's for 2.6% of case cells and 1.3% of control cells (`error_kinds.tsv`).

## Conclusion

The gap likely reflects a small, broad increase in confusion between related types, enlarged by macro averaging over rare types. Depth and PMI may contribute. These data cannot separate altered expression in cases from less reliable author labels, unrecorded batch or RIN.

## Figure

`cmc_case_f1.png`. (A) Per-sample metrics for controls (grey) and cases (coloured); dots are samples, numbers are control minus case means. (B) Contribution of each type's F1 difference to the gap; positive values mean lower F1 in cases. (C) Difference after adjustment. Adjustment reduced the gap without removing it.
