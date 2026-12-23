# Cortical vs hippocampal excitatory calls, split vs no-split family

## Methods

We reran the mouse benchmark with annotation-benchmark predict (main 7f62bc6; seven queries, 68 samples; four references; subsample 50, 100, 500; scvi_rf, scvi_knn, seurat; census 2024-07-01) once (run_predict.sh). Predictions depend only on subclass, so we scored them twice at cutoffs 0 and 0.5 (run_score.sh): with the main hierarchy (score_nosplit) and with branch split-glutamatergic-family (score_split), whose truth was rebuilt by make_split_predict_dir.py. Outputs are in /cosmos/data/nextflow-eval-pipeline/results/annotation-benchmark-mm-probs-2026-10-28/. analyze.py computed leakage from the probs.tsv.gz argmax and from the score_split predicted_meta files. glmm_rank.R fitted the evaluation_summary.nf ordered-beta GLMM to family macro F1.

## Results

With the whole_cortex reference, scvi_knn called 76.5%, 64.7% and 40.4% of cortical excitatory cells hippocampal at subsample 50, 100 and 500 (cutoff 0). scvi_rf called 21.5%, 9.2% and 7.1%, and seurat called 0.1 to 0.2% (leakage_probs.tsv). Under whole_cortex, at most 5.9% of hippocampal cells were called cortical. The MOp atlas has no hippocampal types, so it called 79 to 98% of them cortical. Counts from predicted_meta matched the probability-based counts exactly in all 288 groups (leakage_scored.tsv).

The split lowered mean family macro F1 by 0.013 to 0.025 for scvi_knn and by at most 0.009 for the other methods (family_macro_f1.tsv). It did not change either ranking. Methods ranked scvi_knn, seurat, scvi_rf, and subsamples ranked 500, 100, 50, under both taxonomies (glmm_rank.tsv; scvi_knn 0.951 to 0.941).

![Leakage](leakage_probs.png)

Rows a and c show the fraction of cortical excitatory cells called hippocampal and of hippocampal cells called cortical, pooled over cells. Rows b and d show the split-taxonomy F1 of the true family (mean over samples, from family_label_metrics.tsv). Columns are references, colours methods and line styles cutoffs. scvi_knn lost cortical glutamatergic F1 (0.38 to 0.75 at cutoff 0, against at least 0.85 for the other methods) because recall fell; precision stayed at or above 0.88 everywhere.

![Leakage vs F1](leakage_vs_f1.png)

Each point is one study, reference, subsample, method and cutoff in the three cortical studies (108 per cutoff, leakage_vs_f1.tsv). Leakage predicted cortical glutamatergic F1 almost exactly at cutoff 0 (a, r = -0.99) but only weakly predicted family macro F1 (b, r = -0.44), so macro F1 hides the error.

![Neuron-only study](neuron_only_hippocampal.png)

GSE247339.1 (hippocampal formation) labels its 170 neurons only "Neuron", so they have no excitatory truth and are absent from the plots above. With the whole_cortex reference at cutoff 0, scvi_knn called 70 to 83% of them hippocampal excitatory; seurat called 39 to 47% cortical and 28 to 39% hippocampal (neuron_only_hippocampal.tsv, probability argmax). The true split is unknown.

## Supplementary Note 7 and Figure S5

recheck_note7.py repeated the Note 7 count (non-hippocampal tissue except GSE214244.1, ref_100, cutoff 0) on full-resolution argmax: 3,300 of 37,611 predictions (8.8%) were hippocampal, against 136 of 34,893 (0.39%) in the old collapsed run (note7_recheck_*.tsv). fig_s5_leakage.py drew Figure S5 from s5_calls.tsv (s5_calls.py): per-sample hippocampal calls (A), called subclass (B) and top probability (C) by author cell type; fig_s5_values.tsv holds every number Note 7 quotes, with QC comparisons from qc_all_*.tsv (qc_all_leak.py).

Sha256 of inputs and outputs are in manifest*.json.
