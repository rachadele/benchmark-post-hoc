# Figure 3 / S3 merge drafts

We drew three candidate merges of manuscript Figures 3 and S3 from the current runs (human homo_sapiens_three_classifier_cmc_only, mouse mus_musculus_split_taxonomy; subclass F1, support > 0). prep.py averaged F1 over each study's samples for every cell type x study x classifier x reference x reference size x threshold (study_config_f1.tsv.gz). plot_drafts.py drew the figures into sc-manuscript/assets/images/drafts/.

Option 1 shows, per cell type, the share of F1 variance from each factor. We fitted an OLS model with main effects of study, classifier, reference, reference size and threshold to the study x configuration means and divided each type II sum of squares by the total. The residual holds all interactions. Types from one study have no study term. The SD column gives total spread (variance_decomposition.tsv).

Option 2 shows each study's median F1 (point) and 10-90% range (bar) over all configurations, with the production setting (scVI RF, whole cortex, 500 cells, threshold 0) as a tick (study_spread.tsv).

Option 3 keeps the S3 heatmap, averaged over studies, and adds the between-study SD (median and range over classifier x threshold) and the SD across the heatmap row (sd_summary.tsv). It omits the unknown-fraction row.
