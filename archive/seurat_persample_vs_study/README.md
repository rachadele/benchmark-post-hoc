# Per-sample vs. whole-study Seurat annotation (superseded)

This folder held the per-sample vs. whole-study Seurat comparison behind Figure S7 of sc-manuscript. It is superseded by /space/grp/rschwartz/rschwartz/benchmark-post-hoc/note07_08_compute_modes/pipeline_modes_compute/, which runs all three classifiers in both of the pipeline's own modes (samplesheet input, --process_samples true or false) on sc-annotation-pipeline v2.2.0 (465552e).

The earlier runs here emulated per-sample mode by passing each sample as a separate study, and used a code snapshot (pipeline_code/) whose per-sample mode failed for Seurat. superseded_20261028/ holds the stopped scaling runs (Nextflow work directories deleted), the scripts edited for them and their regenerated scoring outputs, which no longer match the committed Figure S7. Do not use any of these files for the manuscript.
