# Ribosomal and hemoglobin MAD filters (held back from the manuscript)

Status, 2026-11-20: Rachel chose to leave these results out of Supplementary Note 5 and to keep them here.

## Background

The pipeline flagged outliers in percent ribosomal and percent hemoglobin counts until commit b263ef4 (2026-01-10, "remove ribo and hb outliers"), which Rachel made for lack of literature support. Those rules matched symbol prefixes (RP, HB) and so also caught RP11-style lncRNAs, RPGR, HBEGF, HBP1 and HBS1L.

## Methods

We built Ensembl ID lists from NCBI gene_info (downloaded 2026-11-20): 86 ribosomal protein genes (RPL/RPS) and 10 hemoglobin genes in human, and 84 and 10 in mouse. They are saved in /space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/qc_mask_overlap/assets/ribo_hb_genes_{hs,mm}.tsv, with source JSON giving the URL and sha256, and were made by bin/make_ribo_hb_gene_lists.py.

bin/mad_sweep_ribo_hb.py scored each cell's per-sample MAD distance on the same cells as Figure S4. Percent ribo and percent Hb were upper-sided, with default 5 MADs. We also computed a combined score with ribo and Hb added (combined_ribo_hb) and kept the published combined score unchanged. AUCs for unlabeled vs labeled cells were computed per study and then averaged over studies. Outputs are in results/{homo_sapiens,mus_musculus}/mad_sweep_ribo_hb_full/ (mad_auc.tsv, mad_sweep_summary.tsv, manifest.json). The sc-pipeline-updates session ran it, and the work is not committed.

## Results

AUC is the mean over studies, with the range in brackets.

| Metric | Human (3 studies) | Mouse (7 studies) |
|---|---|---|
| ribo | 0.47 (0.42 to 0.51) | 0.56 (0.38 to 0.81) |
| Hb | 0.52 (0.50 to 0.53) | 0.51 (0.47 to 0.55) |
| combined | 0.79 (0.74 to 0.87) | 0.71 (0.53 to 0.87) |
| combined + ribo + Hb | 0.72 (0.67 to 0.81) | 0.66 (0.50 to 0.82) |

Neither metric separated unlabeled from labeled cells better than chance. Adding them lowered the combined AUC in both species. At 5 MADs, the Hb filter flagged 18% of labeled and 18% of unlabeled mouse cells (median over studies), so it removed cells without regard to label. The combined filter with ribo and Hb flagged 7% of labeled human cells and 22% of labeled mouse cells, against 0.4% and 0.2% without them.

## Conclusion

These data do not support restoring ribosomal or hemoglobin filters. The pipeline setting stays as in v2.1.4.
