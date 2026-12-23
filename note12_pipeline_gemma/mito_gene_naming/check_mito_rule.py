#!/usr/bin/env python
"""Compare pct_counts_mito and mito_outlier under the sc-annotation pipeline's
name rule (feature_name startswith MT/mt/Mt, bin/qc_utils.py:118) and an
Ensembl-ID rule (the 13 protein-coding + 2 rRNA chrM genes).

Mirrors qc_utils.get_qc_metrics/is_outlier: per sample, upper outlier only,
median + nmads * MAD with nmads=20 (process_QC.py default).

Usage: check_mito_rule.py OUT_TSV H5AD [H5AD ...]
"""
import sys, os, hashlib, datetime, json
import numpy as np
import pandas as pd
import anndata as ad
from scipy.stats import median_abs_deviation

CHRM = {
    "human": [  # ND1 ND2 COX1 COX2 ATP8 ATP6 COX3 ND3 ND4L ND4 ND5 ND6 CYTB RNR1 RNR2
        "ENSG00000198888", "ENSG00000198763", "ENSG00000198804", "ENSG00000198712",
        "ENSG00000228253", "ENSG00000198899", "ENSG00000198938", "ENSG00000198840",
        "ENSG00000212907", "ENSG00000198886", "ENSG00000198786", "ENSG00000198695",
        "ENSG00000198727", "ENSG00000211459", "ENSG00000210082"],
    "mouse": [
        "ENSMUSG00000064341", "ENSMUSG00000064345", "ENSMUSG00000064351", "ENSMUSG00000064354",
        "ENSMUSG00000064356", "ENSMUSG00000064357", "ENSMUSG00000064358", "ENSMUSG00000064360",
        "ENSMUSG00000065947", "ENSMUSG00000064363", "ENSMUSG00000064367", "ENSMUSG00000064368",
        "ENSMUSG00000064370", "ENSMUSG00000064337", "ENSMUSG00000064339"],
}
NMADS = 20


def upper_outlier(x):
    return x > np.median(x) + NMADS * median_abs_deviation(x)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main(out, paths):
    rows = []
    for p in paths:
        a = ad.read_h5ad(p)
        org = "mouse" if a.var_names[0].startswith("ENSMUSG") else "human"
        names = a.var["feature_name"].astype(str)
        by_name = names.str.startswith(("MT", "mt", "Mt")).values
        by_id = a.var_names.isin(CHRM[org])
        X = a.X.tocsr() if hasattr(a.X, "tocsr") else a.X
        tot = np.asarray(X.sum(1)).ravel()
        keep = tot > 0
        pn = np.asarray(X[:, by_name].sum(1)).ravel()[keep] / tot[keep] * 100
        pi = np.asarray(X[:, by_id].sum(1)).ravel()[keep] / tot[keep] * 100
        on, oi = upper_outlier(pn), upper_outlier(pi)
        rows.append(dict(
            file=os.path.basename(p), organism=org, n_cells=int(keep.sum()),
            n_genes_name_rule=int(by_name.sum()), n_genes_id_rule=int(by_id.sum()),
            n_overlap=int((by_name & by_id).sum()),
            id_rule_names=",".join(names[by_id]),
            median_pct_mito_name=round(float(np.median(pn)), 3),
            median_pct_mito_id=round(float(np.median(pi)), 3),
            p95_pct_mito_id=round(float(np.percentile(pi, 95)), 3),
            outliers_name=int(on.sum()), outliers_id=int(oi.sum()),
            outlier_flag_changed=int((on != oi).sum()),
            sha256=sha256(p)))
        print(rows[-1], flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(out, sep="\t", index=False)
    with open(out + ".manifest.json", "w") as f:
        json.dump(dict(script=os.path.abspath(__file__), nmads_mito=NMADS,
                       data_version="eval-pipeline unlabeled_queries *_ratio_native h5ad",
                       generated=datetime.datetime.now().isoformat(timespec="seconds"),
                       inputs={r["file"]: r["sha256"] for r in rows}), f, indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
