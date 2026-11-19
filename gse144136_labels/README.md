# GSE144136 author labels and layer markers

We asked whether the low benchmark score of GSE144136 (Nagy et al. 2020, dlPFC) came from its author-to-subclass mapping.

## Methods

`mapping_table.py` read the relabel file (`annotation-benchmark/meta/relabel_homo_sapiens/GSE144136_relabel.tsv`), the deposited Gemma h5ads, and scvi_rf predictions against the aggregated whole cortex reference (census 2024-07-01, ref_500, cutoff 0). For each author cluster we computed the share of each predicted subclass per sample, then the mean over samples; pooled shares are given separately. F1 per mapped subclass is the mean over samples from `label_results.tsv.gz` (`homo_sapiens_three_classifier_cmc_only`). Outputs: `mapping_table.tsv`, `prediction_shares_long.tsv`, `f1_whole_cortex_scvi_rf.tsv`.

`marker_expression.py` computed, for 13 layer and projection-class markers, the fraction of cells with counts above zero and the mean of log1p(counts per 10,000). References were the Census ref_500 h5ads in `eval-references` (SEA-AD DLPFC, SEA-AD MTG, whole cortex; IT is one merged subclass there) and the SEA-AD MTG author release (`SEAAD_MTG_RNAseq_final-nuclei.2026-06-22.h5ad`, UMIs layer, author Subclass, 500 nuclei per excitatory subclass from donors without dementia, seed 42; reference values are pooled cells). GSE144136 Ex clusters were scored per sample (at least three cells) and averaged over samples. Outputs: `markers_reference.tsv`, `markers_gse144136_per_sample.tsv`, `markers_gse144136_mean_over_samples.tsv`.

`manifest.json` merges the per-script manifests (`manifest_mapping.json`, `manifest_markers.json`) with input and output sha256, data versions and timestamps. The 33 GB SEA-AD file was identified by size and release date, not hashed.

## Results

Ex_2_L5 and Ex_5_L5 (mapped L5 ET) lacked ET markers (FEZF2, POU3F1, LRATD2 detected in 0 to 14% of cells, against 78%, 78% and 28% in SEA-AD L5 ET) and went 94% and 91% to IT. Ex_4_L_6 (mapped L6 CT) expressed THEMIS (58%) with little FOXP2 or SYT6, the L6 IT profile, and went 94% to IT. Ex_8_L5_6 (mapped L5/6 NP) lacked HTR2C (2%) and went to L6 CT and L6b, while Ex_9_L5_6 carried ET markers. Ex_1_L5_6 matched NP.
