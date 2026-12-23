# it5n effect on all cell types

## Aim

We tested whether the it5n scheme (L2/3-6 IT at 5N, every other merged label at N) decreased F1 for cell types other than cortical excitatory neurons.

## Methods

it5n_all_types.py read the scored outputs of /cosmos/data/nextflow-eval-pipeline/results/fine_type_pilot_2026-11-09 (baseline and it5n; N = 50, 100, 500; kNN, RF, Seurat; three references; cutoff 0). It took per-sample precision, recall and F1 from the pipeline's summary.scores files at subclass and class level, then averaged over samples, per reference and after averaging references within sample. It did not pool cells or weight. Destinations came from the argmax of probs.tsv.gz, the reference label before collapsing to the author level. Author labels in both queries were coarse (GSE124952: Excitatory, Inhibitory and glia), so L5 ET, L6 CT, NP, L6b and interneuron subclasses had no F1. We report their predicted shares instead.

## Results

At |dF1| >= 0.05, 21 reference-averaged subclass rows changed. Seven increased and 14 decreased (f1_changes_ge005.tsv). Cortical glutamatergic F1 increased for kNN (0.46 to 0.89 at N = 100). RF decreased DG (0.85 to 0.53 at N = 100), CA1-ProS, CA3, PFC astrocytes and GABAergic cells at N = 50. Seurat decreased CA1-ProS and CA3 at N = 50 and 100. In each RF loss the lost cells went to L2/3-6 IT (DG at N = 50: 0.17 to 0.72; GABAergic: 0.03 to 0.19; destinations_base_vs_it5n.tsv). In PFC excitatory cells, CT and L6b shares decreased slightly under kNN and RF, whereas NP and L5 ET did not change. kNN interneuron subclass shares did not change. The Yao SMART-Seq v4 reference held the largest per-reference losses.

## Conclusion

it5n moved cells from other types to L2/3-6 IT in RF and, to a lesser extent, Seurat. kNN changed only the hippocampal calls on PFC excitatory cells.

## Figure

it5n_vs_base_by_type.png (it5n_vs_base_by_type.py; manifest_it5n_vs_base_by_type.json; tests in it5n_vs_base_by_type_wilcoxon.tsv):
Per-sample subclass F1 (mean over three references) at N = 500 for baseline and it5n, by author cell type and classifier, in GSE124952 PFC (15 samples) and GSE185454 hippocampus (four samples), cutoff 0.
Hollow boxes show baseline and filled boxes it5n, with one grey point per sample; parentheses give mean cells per sample. Asterisks mark paired Wilcoxon signed-rank tests with Benjamini-Hochberg q < 0.05 (*), < 0.01 (**) or < 0.001 (***) over all 45 tests. With four samples the smallest exact two-sided p is 0.125, so no hippocampal row can reach significance. Hippocampal glutamatergic is omitted because it5n gave it no score.
it5n increased cortical glutamatergic F1 for kNN and RF (q = 0.001 each), whereas no other PFC type changed significantly (the Seurat CA3 and CA1-ProS decreases occurred only at N = 50 and 100; metrics_base_vs_it5n.tsv).

In the hippocampus, median per-sample differences (it5n minus baseline) were -0.22 for RF DG, -0.04 to -0.05 for RF CA1-ProS, CA3 and oligodendrocytes, -0.02 for kNN CA3 and +0.05 for Seurat CA1-ProS. All other hippocampal rows were within 0.02 of zero (it5n_vs_base_by_type_wilcoxon.tsv).
