# kNN hippocampal calls vs reference subsample size

We ran released pipeline v2.1.2 (/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-v212, test_mouse profile, local GSE124952 mex, no Gemma) with knn and rf at subsample_ref 100 and 500, plus knn at 100 with the pre-2211947 per-census-cell_type subsampling (/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note10_hippocampal/knn_hippocampal_subsample/pipeline_celltype_subsample, diff in pipeline_celltype_subsample.diff). Launcher: run_all.sh; tables: summarize.py.

## Results

Of 20,127 author-Excitatory cells (no QC mask applied), knn called 68.8% hippocampal at n=100 and 43.2% at n=500; rf called 10.1% and 9.7%. Per-census-cell_type subsampling cut knn to 11.0%. The reference had five hippocampal subclasses against one IT subclass in both subclass-grouped runs (500 vs 100 cells at n=100, 2,347 vs 500 at n=500), so raising n kept the ratio; the census-cell_type grouping gave 201 hippocampal vs 590 IT cells. Family macro F1: knn 0.881/0.883, rf 0.792/0.905, knn census-grouped 0.870.

Sources: summary.tsv, per_sample.tsv, ref_counts.tsv, manifest.json (sha256 of every prediction file). Shared inputs were unchanged (input_hashes_before.txt equals input_hashes_after.txt).
