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

it5n_vs_base_by_type.png (it5n_vs_base_by_type.py; manifest_it5n_vs_base_by_type.json):
Change in subclass F1 (it5n minus baseline) per author cell type in two mouse queries (GSE124952 PFC, 15 samples; GSE185454 hippocampus, four samples), per-sample means averaged over three references, cutoff 0.
In A, colour gives the change by classifier and N, printed where |ΔF1| >= 0.05, parentheses give mean cells per sample, and n/a marks an author label with no it5n score. In B, hollow (baseline) and filled (it5n) points give the share of each type's cells called L2/3-6 IT at N = 500, coloured by classifier.
it5n increased kNN cortical glutamatergic F1 at every N, whereas RF decreased DG F1 at every N as DG cells moved to L2/3-6 IT. Seurat decreased CA3 F1 at N = 50 and 100 and CA1-ProS F1 at N = 50, a result from four hippocampal samples.
