# Why so many cells lack author labels

Date: 2026-09-29

## Observation

In most studies, the author labels cover far fewer cells than Gemma holds. In GSE247339.2, Gemma has 140,868 cells and the author file labels 44,752 (32%). The benchmark h5ads under `get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true/h5ad/` keep only labeled cells, which is why the study totals we usually see are the labeled counts.

## Checks and commands

1. Label files come from Gemma's REST endpoint `datasets/<study>/cellTypeAssignment` (see `get_gemma_data.nf/main.nf`, lines 20 to 53). They list labeled cells only. A backup from before the ground-truth swap (`get_gemma_data.nf/GSE247339_pre_groundtruth_backup_20260902/`) had a coarse CTA covering all 140,868 GSE247339.2 cells. The current author CTA covers 44,752.

2. The benchmark h5ads hold only labeled cells:

   ```python
   import anndata as ad, glob
   for s in ["GSE124952", "GSE247339.2", "GSE199460.2"]:
       fs = sorted(glob.glob(f"h5ad/{s}/*.h5ad"))
       print(s, len(fs), sum(ad.read_h5ad(f, backed="r").n_obs for f in fs))
   # GSE124952 15 files 33659; GSE247339.2 18 files 44752; GSE199460.2 2 files 227
   ```

3. Per-sample coverage (mex barcodes vs rows in the author file):

   ```bash
   G=/space/grp/rschwartz/rschwartz/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true
   for d in $G/mex/$s/*/; do sid=$(basename $d | cut -d_ -f1)
     echo "$sid mex=$(zcat $d/barcodes.tsv.gz | wc -l) author=$(awk -F'\t' -v s=$sid '$1==s' $G/cell_type_assignments/$s.celltypes.tsv | wc -l)"; done
   ```

   Some samples have no labels at all: two in GSE185454, one in GSE199460.2 and two each in GSE247339.1 and GSE247339.2.

4. Quality of labeled vs unlabeled cells, from the raw mex matrices:

   ```bash
   /home/rschwartz/anaconda3/envs/scanpyenv/bin/python scripts/qc_labeled_vs_unlabeled.py
   ```

   This writes `figures/qc_labeled_vs_unlabeled.png`, `results/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled.tsv` (per sample, 10th/50th/90th percentiles of UMI and detected genes for each group), `qc_labeled_vs_unlabeled_by_study.tsv` (per study, median of the per-sample medians) and `manifest.json` (input sha256s).

## Empty sample

Sample 1161367 (EC.APP.2) in GSE214244.1 has an all-zero count matrix in Gemma (the mex header reports 0 non-zero entries across 12,803 barcodes). The benchmark h5ads already leave it out. Both scripts now skip samples with an empty matrix, and `scripts/unannotated_cells.py` lists them under `empty_matrix_samples_skipped` in `results/unannotated/manifest.json`. The Gemma data for this sample should be reported.

## Result

Values below come from `results/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled_by_study.tsv` (median UMIs per cell, taken as the median over samples).

| study | cells | labeled | frac labeled | UMI labeled | UMI unlabeled | genes labeled | genes unlabeled |
|---|---|---|---|---|---|---|---|
| GSE124952 | 41,615 | 33,659 | 0.81 | 8,260 | 4,158 | 2,952 | 1,566 |
| GSE181021.2 | 21,749 | 8,997 | 0.41 | 2,419 | 1,140 | 1,244 | 604 |
| GSE185454 | 30,323 | 14,781 | 0.49 | 6,368 | 3,864 | 2,606 | 1,938 |
| GSE199460.2 | 40,969 | 283 | 0.01 | 3,260 | 3,476 | 1,701 | 1,777 |
| GSE214244.1 | 45,247 | 30,113 | 0.67 | 4,109 | 1,075 | 2,158 | 782 |
| GSE247339.1 | 175,606 | 48,639 | 0.28 | 652 | 57 | 459 | 44 |
| GSE247339.2 | 140,868 | 44,752 | 0.32 | 608 | 126 | 408 | 83 |

In six of the seven studies, unlabeled cells have fewer UMIs and genes than labeled cells. The gap ranges from about 60% of the labeled UMI median (GSE185454) to under 10% (GSE247339.1). In GSE247339.1 and GSE247339.2 the median unlabeled cell has under 130 UMIs, which looks like empty or broken droplets. Gemma appears to hold matrices that were filtered less strictly than the authors filtered theirs, and the authors dropped the low-quality barcodes before labeling. So most unlabeled cells were removed by author QC, and the labels were not lost.

GSE199460.2 is the exception. Its unlabeled cells match labeled cells in quality, and its labels are vascular subtypes ("venous", "cap venous"). The author file there covers a vascular subset only, so the missing labels reflect limited annotation scope rather than QC.

## Figure

`figures/qc_labeled_vs_unlabeled.png` shows, per study, per-cell UMIs (left) and detected genes (right) on a log scale for author-labeled (green) and unlabeled (orange) cells. Boxes span the 25th to 75th percentiles, the line marks the median, and whiskers reach the 5th and 95th percentiles. An orange box sitting below the green one means the unlabeled cells are lower quality. The gap is largest in GSE247339.1 and GSE247339.2, and GSE199460.2 shows none.

## Why it matters

The pipeline QC mask (per-sample MAD, nmads 20/5/5/5) catches only 14% of unlabeled cells in GSE124952. When a sample holds mostly junk barcodes, the median and MAD shift toward the junk, so MAD cutoffs miss much of it. Masking unlabeled cells will likely need tighter nmads or absolute floors on UMIs and genes. Treat samples with no labels and GSE199460.2 separately.
