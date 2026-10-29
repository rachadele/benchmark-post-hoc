# kNN hippocampal calls in production mouse runs

## Methods

We searched for production mouse launches of /space/grp/Pipelines/sc-annotation-pipeline. The install's own history held only 2025 test runs. The Gemma curation agent (batch_advance.py, sc_annotation_submit in gemma_curation_agents/agents/batch_executor/commands.py) launched four mouse runs under /home/amaximo/batch_advance, all at v2.1.1 (install reflog: v2.1.1 checked out 2026-10-19 11:29 to 2026-10-27 13:31), knn, subsample_ref 100. Two failed before classification. We found no production mouse run at v2.1.0 or earlier, nor at v2.1.2. census.py read the per-cell family and class predictions, sample metadata and QC mask (no reruns). Excitatory meant family "glutamatergic neuron"; hippocampal meant class "hippocampal neuron". Upload status came from the LOAD_CTA task logs; we made no Gemma API calls.

## Results

per_dataset.tsv and per_sample.tsv list five datasets. The canary (GSE214273, GSE181021.2, GSE234278; 2026-10-19) ran with --upload_gemma false. GSE152715.1 and GSE152715.2 (2026-10-20) uploaded class, family and subclass CTAs (ids 436549 to 436554) through the staging CLI, which writes to the production database.

Non-hippocampal tissue above 20%: GSE152715.2 (P0 neocortex, 0.805, uploaded) and GSE181021.2 (adult PFC, 0.641, not uploaded). Hippocampal datasets: GSE152715.1 (0.929), GSE234278 (0.702), GSE214273 (0.694).

Sources: /home/amaximo/batch_advance/sc_pipeline*/run_mm_*; manifest.json holds input sha256 values and the run timestamp.

## Rerun with v2.1.3 (RF, 500 cells per subclass)

We reran the five datasets with v2.1.3, upload off (`rerun_v2.1.3/`, `census.py --out rerun_v2.1.3 rerun_v2.1.3`). The hippocampal fraction of predicted excitatory neurons fell from 0.805 to 0.046 in GSE152715.2 (neocortex) and from 0.641 to 0.224 in GSE181021.2 (PFC). In the hippocampal datasets it went from 0.929 to 0.515 (GSE152715.1), 0.694 to 0.526 (GSE214273) and 0.702 to 0.759 (GSE234278); without author labels we cannot say which is correct there.
