"""Depth statistics of depositor-unfiltered GEO matrices in Gemma's download folder, for GSMs our Gemma export holds.

GSE181021 and GSE269482 were deposited as raw (unfiltered) 10x matrices; Gemma's export of the same GSMs holds under
1% of the barcodes. For each matched GSM we computed, on the deposit, the barcode count, barcodes with any UMI, median
UMI and the share of barcodes under 500 UMIs (over all listed barcodes and over barcodes with at least one UMI).
"""
import datetime, hashlib, json, os, sys
import numpy as np, pandas as pd, scipy.io
GEO = "/space/gemmaData/download/singleCellData/GEO"
out = sys.argv[1]
ps = pd.read_csv(f"{out}/per_sample.tsv", sep="\t")
m = ps[ps.study.isin(["GSE181021.2", "GSE269482"]) & ps.gsm.notna()]
rows, man = [], {"timestamp_start": datetime.datetime.now().isoformat(timespec="seconds"), "inputs": {}}
for _, r in m.iterrows():
    d = f"{GEO}/{r.study.split('.')[0]}/{r.gsm}/"
    X = scipy.io.mmread(d + "matrix.mtx.gz").tocsc(); umi = np.asarray(X.sum(0)).ravel()
    nz = umi[umi > 0]
    rows.append({"study": r.study, "gsm": r.gsm, "sample_id": r.sample_id, "geo_n_barcodes": len(umi),
                 "geo_n_barcodes_umi_gt0": len(nz), "geo_umi_median_all": np.median(umi), "geo_umi_median_gt0": np.median(nz),
                 "geo_share_umi_lt500_all": (umi < 500).mean(), "geo_share_umi_lt500_gt0": (nz < 500).mean(),
                 "geo_n_umi_ge500": int((umi >= 500).sum()), "gemma_n_barcodes": r.n_barcodes,
                 "gemma_umi_min": r.umi_min, "gemma_share_umi_lt500": r.share_umi_lt500})
    st = os.stat(d + "matrix.mtx.gz")
    man["inputs"][d + "matrix.mtx.gz"] = {"bytes": st.st_size, "mtime": datetime.datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds")}
t = pd.DataFrame(rows).sort_values(["study", "gsm"])
t.to_csv(f"{out}/geo_raw_deposits.tsv", sep="\t", index=False, float_format="%.6g")
man["timestamp_end"] = datetime.datetime.now().isoformat(timespec="seconds")
man["output_sha256"] = hashlib.sha256(open(f"{out}/geo_raw_deposits.tsv", "rb").read()).hexdigest()
json.dump(man, open(f"{out}/geo_raw_deposits_manifest.json", "w"), indent=1)
print(t.round(4).to_string())
