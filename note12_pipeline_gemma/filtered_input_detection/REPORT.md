# Detecting author-filtered query inputs (2026-12-19)

## What ran
No upstream job existed (watcher session `no_such_job_session`), so we ran the investigation directly. `filtered_input_detection.py` (tmux `filtered_input_detection2`) read every barcode of 986 Gemma MEX samples from nine human and seven mouse QC-audit studies and computed, per sample, UMI, gene and % mito extremes, the unlabeled proportion and flags at the configuration cutoffs (human 3/3.5/3/10, mouse 2.5/2.5/2/6). Study values are medians over samples. It passed. Mouse per-sample flag proportions matched `benchmark-post-hoc/mouse_test_sample_26pct/audit_per_sample.tsv` within 0.005 points on 68 samples (`results/audit_check.tsv`).

## Results
All six author objects (CMC, GSE144136, GSE174332, GSE180928.1, Ling-2024, Mathys-2023) had a median unlabeled proportion below 1%; every GEO MEX study exceeded it (GSE157827 lowest, 2.8%). The rule "unlabeled below 1%" separated the 16 studies without error (`results/rule_eval.tsv`). Gene floors did not separate: human GEO MEX samples also started near 300 genes, so "minimum genes ≥ 200" made five false calls. Author objects had no sharp edge at the minimum. The best label-free rule (no chrM genes, or maximum % mito ≤ 25) called all six author objects plus GSE211870 and GSE214244.1, whose GEO deposits were already capped near 10–18% mito. GEO MEX deposits were therefore often partly filtered.

Outputs: `results/per_study.tsv`, `results/per_sample.tsv`, `results/rule_eval.tsv`, copied to `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/filtered_input_detection/`.

## Manifest (sha256, `results/manifest.json`)
per_sample.tsv 326d66ac…f886; per_study.tsv 58385ca8…9ee5; rule_eval.tsv 6bfd6736…c14f; audit_check.tsv 2dfca9b0…91da9. data_version: get_gemma_data.nf all_homo_sapiens_samples and study_names_mouse…_true, as on disk 2026-12-19.

## Open questions
The label rule needs author labels, which new data lack. Missing chrM genes is an import artifact, not proof of filtering. GSE180928.1 deposit format is unrecorded. No figure was made (palette lacks mouse study and input-type colors).
