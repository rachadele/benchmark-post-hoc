# gemma_qc: built from raw Gemma counts, author labels and QC masks

| Analysis | Script / process | Built from | Question |
|---|---|---|---|
| `qc_labeled_vs_unlabeled/` | `bin/qc_labeled_vs_unlabeled.py` / `QC_LABELED_VS_UNLABELED` | Gemma mex matrices and author CTAs in `get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true/` | Are unlabeled cells lower quality? What is the unlabeled:labeled ratio per study? |
| `unannotated/` | `bin/unannotated_cells.py` / `UNANNOTATED_CELLS` | The same, plus QC masks: GSE124952 from `sc-annotation-pipeline-rachel-dev/results/`, the other six from `qc_counts/` | How many unannotated cells does the QC mask catch? How many masked cells are unannotated? What cell types are they predicted to be? |
| `threshold_sweep/` | `bin/threshold_sweep.py` / `THRESHOLD_SWEEP` | Gemma mex matrices and author CTAs | Which nmads or UMI/gene floor masks unannotated cells while keeping labeled ones? |
| `paper_counts/` | `bin/split_composition.py`, `bin/compare_paper_counts.py` / `SPLIT_COMPOSITION`, `COMPARE_PAPER_COUNTS` | `qc_labeled_vs_unlabeled/`, Gemma sample metadata, and `assets/paper_reported_counts.tsv` (hand-curated, see `docs/`) | Do the labeled counts on disk match the papers' final counts? |

## Figures

`qc_labeled_vs_unlabeled/figures/qc_labeled_vs_unlabeled.png` compares labeled (green) and unlabeled (orange) cells per study on UMIs, detected genes, % mito and the residual from the genes-vs-counts fit. Boxes span the 25th to 75th percentiles and whiskers the 5th to 95th. Unlabeled cells have fewer UMIs and genes in every study except GSE199460.2. The gap is largest in GSE247339, where the median unlabeled cell has under 130 UMIs. Mito is higher in unlabeled cells only in GSE247339 (`qc_labeled_vs_unlabeled_by_study.tsv`).

`qc_labeled_vs_unlabeled/figures/unlabeled_ratio_by_study.png` shows unlabeled cells per labeled cell for each study, on a log scale. Bars give the pooled ratio, which also appears under each study name, and dots give single samples. These ratios set how many unlabeled cells the eval test adds (`unlabeled_ratio_by_study.tsv`).

`unannotated/figures/unannotated_masked.png` gives one bar per study, with its unannotated cells split into masked (orange) and unmasked (grey). `masked_unannotated.png` splits the masked cells into unannotated (orange) and annotated (green). `predicted/unannotated_predicted_<level>.png` shows the predicted cell types of unannotated cells, split by mask status. Only GSE124952 has predictions there.

`threshold_sweep/figures/threshold_sweep.png` has one panel per study and one line per rule, with one point per nmads or floor value. The x axis is the fraction of annotated cells masked and the y axis the fraction of unannotated cells masked, so the best settings sit top left. The star marks the UMI and gene part of the current mask.
