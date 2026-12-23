"""Pick candidate studies for the two untested cases of Gemma issue #1704 from per_sample.tsv / per_study.tsv.

Case 1: depositor- or author-filtered sample with median UMI < 500, or share of barcodes under 500 UMIs > 0.2.
Case 2: unfiltered sample with share in (0.2, 0.45]. "Filtered" status is from DEPOSIT below (GEO text saved in
geo_text/, Gemma download folder, and benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/qc_mask_overlap/assets/paper_qc_thresholds.tsv).
"""
import sys, hashlib, json, datetime
import pandas as pd
out = sys.argv[1]
# study -> (GEO, assay, who filtered, evidence)
DEPOSIT = {
 "GSE144136": ("GSE144136", "10x Chromium 3' v2 snRNA-seq", "author (filtered cells, author h5ad)",
               "GEO lists *_filtered_cells.csv and GeneBarcodeMatrix_Annotated; paper: barcodes with <110 genes removed; observed UMI floor 295-330"),
 "Mathys-2023": ("none (Synapse ROSMAP deposit; accession not recorded on disk)", "10x Chromium snRNA-seq", "author (per-donor MEX)",
                 "paper: per-sample IQR outlier removal (k=3) on genes, UMIs, % mito; every barcode labeled"),
 "GSE157827": ("GSE157827", "10x Chromium snRNA-seq", "depositor (GEO MEX; Gemma and GEO barcode counts equal; caller not checked)",
               "Gemma and GEO barcode counts equal; deposit keeps barcodes below the paper's 200-gene floor (genes_min 47)"),
 "GSE280524": ("GSE280524", "10x Chromium 3' v3 snRNA-seq, hashtag-pooled (DemuxEM)", "depositor (per-GSM h5ad)",
               "GEO: 'Nuclei with genes lower than 350 ... were removed'; observed genes_min 105-253 and UMI min 177-414 in Gemma"),
 "GSE247339.1": ("GSE247339", "Drop-seq scRNA-seq (not 10x)", "depositor (partial; Gemma and GEO barcode counts equal)",
                 "GEO: Drop-seq DGE matrices; deposit keeps barcodes down to ~12 UMIs, below the paper's 300-UMI/200-gene cell floor"),
 "GSE247339.2": ("GSE247339", "Drop-seq scRNA-seq (not 10x)", "depositor (partial; Gemma and GEO barcode counts equal)",
                 "as GSE247339.1"),
 "GSE181021.2": ("GSE181021", "10x Chromium", "Gemma (deposit is raw: 737,280 barcodes per GSM)", "geo_raw_deposits.tsv"),
 "GSE269482": ("GSE269482", "10x Chromium", "Gemma (deposit is raw: 1.3-2.4 M barcodes per GSM)", "geo_raw_deposits.tsv"),
}
ps = pd.read_csv(f"{out}/per_sample.tsv", sep="\t"); st = pd.read_csv(f"{out}/per_study.tsv", sep="\t")
ps = ps[ps.n_barcodes > ps.n_zero_umi]  # drop the all-zero GSE214244.1 sample (empty matrix in Gemma export)
ps["case1_sample"] = (ps.umi_median < 500) | (ps.share_umi_lt500 > 0.2)
g = ps.groupby("study")
cand = pd.DataFrame({"n_samples_case1": g.case1_sample.sum(), "n_samples": g.size()}).reset_index()
cand = cand[cand.n_samples_case1 > 0].merge(st, on=["study", "n_samples"], how="left")
cand["case"] = "1"
for c, i in (("geo", 0), ("assay", 1), ("filtered_by", 2), ("evidence", 3)):
    cand[c] = cand.study.map(lambda s: DEPOSIT.get(s, ("", "", "", ""))[i])
cols = ["case", "study", "organism", "in_benchmark", "geo", "assay", "filtered_by", "n_samples", "n_samples_case1",
        "n_samples_median_lt500", "n_samples_share_0.2_0.45", "med_n_barcodes", "med_umi_min", "med_umi_median", "min_umi_median",
        "max_umi_median", "med_share_umi_lt500", "min_share_umi_lt500", "max_share_umi_lt500", "med_labeled_share", "evidence"]
cand[cols].sort_values(["in_benchmark", "med_share_umi_lt500"], ascending=[False, False]).to_csv(
    f"{out}/candidates.tsv", sep="\t", index=False, float_format="%.4g")
geo = pd.read_csv(f"{out}/geo_raw_deposits.tsv", sep="\t")
c2 = ((geo.geo_share_umi_lt500_all > 0.2) & (geo.geo_share_umi_lt500_all <= 0.45)).sum()
gemma_unf = ps[(ps.share_umi_lt500 > 0.2) & (ps.share_umi_lt500 <= 0.45) & ps.study.map(
    lambda s: DEPOSIT.get(s, ("", "", "author", ""))[2]).str.startswith("Gemma")]
print(cand[cols[:-1]].round(3).to_string())
print(f"case 2: raw GEO deposits with share in (0.2,0.45]: {c2} of {len(geo)}; share range {geo.geo_share_umi_lt500_all.min():.4f}-{geo.geo_share_umi_lt500_all.max():.4f}; Gemma-filtered samples in range: {len(gemma_unf)}")
