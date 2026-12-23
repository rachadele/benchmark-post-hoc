# Reference coverage

## Question

Benchmark macro F1 averages per-label F1 only over cell types the reference contains (annotation-benchmark/score/bin/utils.py sets F1 to NaN where ref_support is 0). We asked whether the reference ranking changes when references are compared on equal terms.

## Methods

`reference_coverage.py` read per-label F1 at cutoff 0 (subsample_ref 100, with 500 and class level as checks) for the nine final human studies and seven mouse studies, and recomputed per-sample macro F1 three ways: baseline (the reference's own types; reproduces the stored macro F1 and the existing config ranking to 1e-8), shared (types present in every reference: 20 human, 17 mouse subclasses) and penalized (every author type present in at least one reference, F1 = 0 where this reference lacks it). Each scheme was ranked with evaluation_summary.nf/bin/plot_config_ranking.py (study means, paired bootstrap over studies). We also compared each reference with whole cortex on their shared types.

## Results

In human, types missing from SEA-AD DLPFC (immune, pericyte, SMC, T cell) held 0.3% of evaluated query cells (`coverage.tsv`), so the penalty lowered its subclass F1 by 0.008 and changed no ranking: SEA-AD DLPFC stayed first for Seurat and scVI + RF, whole cortex stayed eighth or ninth of eleven (`ranking.tsv`). On their shared types every reference except DDPCD and HMCAS (and STDFTD for Seurat and scVI + RF) beat whole cortex (`pairwise_vs_whole_cortex.tsv`). At subsample 500 with Seurat, whole cortex tied the best references (0.848 vs 0.848 for DACCA, penalized). In mouse, the two Allen cortex/hippocampus references lacked OPC, macrophage, neural stem cell and pericyte (11.2% of cells), and whole cortex moved from third to first under the penalty.

![](fig_reference_coverage.png)

Figure. Mean subclass macro F1 per reference under the baseline and coverage-penalized schemes (the shared-type scheme stays in `ranking.tsv`), per method and organism (bars: bootstrap 95% intervals over studies).

## Absent author types

`absent_type_assignments.py` read the per-cell predictions (ref_100, cutoff 0) of every final query against each reference lacking some author type. Absent-type cells mostly went to a related type (`absent_type_assignments.tsv`): human pericyte and SMC to VLMC (SEA-AD DLPFC, 97% and 67-74%), immune to microglia, PAX6 to SNCG and chandelier to PVALB; mouse OPC to oligodendrocyte (41-94%), macrophage to microglia. T cells scattered, mouse neural stem cells went to "Neuron" and hippocampal cells to L2/3-6 IT and L5 ET on the motor cortex reference. With scVI + RF, scattered types (T cell, neural stem cell, OPC, CA3) had low confidence and a 0.5 cutoff made 80-100% of them unknown; other calls kept confidence near that of correct calls. The receiving labels were contaminated (`contamination_by_predicted_label.tsv`): 45-59% of human VLMC calls were pericyte or SMC on the SEA-AD and dissection references, 19-40% of mouse oligodendrocyte calls were OPC, and on the motor cortex reference all L5 ET calls came from hippocampal cells. Cutoffs of 0.25 or 0.5 barely changed these fractions.

![](fig_absent_type_assignments.png)

Figure. Percent of each absent author type's cells (rows) assigned to each predicted subclass (columns).

![](fig_absent_type_contamination.png)

Figure. Percent of cells called each subclass whose author type the reference lacks.
