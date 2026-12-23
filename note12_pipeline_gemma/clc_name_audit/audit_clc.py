"""Check whether pipeline QC cell level characteristics in Gemma carry the right names.
Test: every cell flagged by a named outlier CLC must also be flagged by the mask CLC (mask = any outlier),
and non_outlier must not overlap the mask. A scrambled upload (names shifted by position) breaks these.
One REST call per dataset, 2 s apart, resumable. Credentials come from GEMMA_USERNAME and GEMMA_PASSWORD."""
import os, sys, time, csv, gemmapy
import numpy as np
inv = sys.argv[1]; out = sys.argv[2]
OUT = ["counts_outlier", "umi_outlier", "genes_outlier", "mito_outlier", "predicted_doublet"]
names = []
seen = set()
for r in csv.DictReader(open(inv), delimiter="\t"):
    if r["short_name"] not in seen:
        seen.add(r["short_name"]); names.append(r["short_name"])
done = set()
if os.path.exists(out):
    done = {r["short_name"] for r in csv.DictReader(open(out), delimiter="\t")}
cols = ["short_name", "status", "n_cells", "mask_true_frac", "non_outlier_true_frac", "non_outlier_in_mask_frac"] + \
       [f"{c}_outside_mask_frac" for c in OUT] + ["verdict"]
new = not os.path.exists(out)
f = open(out, "a"); w = csv.writer(f, delimiter="\t")
if new: w.writerow(cols)
c = gemmapy.GemmaPy(auth=[os.environ["GEMMA_USERNAME"], os.environ["GEMMA_PASSWORD"]])
for s in names:
    if s in done: continue
    row = {"short_name": s}
    try:
        res = c.raw.get_dataset_cell_level_characteristics(s).data
        flags = {}
        for x in res:
            d = x.to_dict(); chars = d["characteristics"]
            cat = chars[0]["category"]
            lut = {ch["id"]: str(ch["value"]).lower() == "true" for ch in chars}
            ids = d["characteristic_ids"]
            flags[cat] = np.array([lut.get(i, False) for i in ids])
        if "mask" not in flags:
            row.update(status="no_mask", verdict="no_clc")
        else:
            m = flags["mask"]; row.update(status="ok", n_cells=len(m), mask_true_frac=round(m.mean(), 4))
            if "non_outlier" in flags:
                n = flags["non_outlier"]
                row["non_outlier_true_frac"] = round(n.mean(), 4)
                row["non_outlier_in_mask_frac"] = round((n & m).sum() / max(n.sum(), 1), 4)
            bad = []
            for cname in OUT:
                if cname in flags:
                    v = flags[cname]
                    fr = round((v & ~m).sum() / max(v.sum(), 1), 4)
                    row[f"{cname}_outside_mask_frac"] = fr
                    if fr > 0.01: bad.append(cname)
            if row.get("non_outlier_in_mask_frac", 0) > 0.01: bad.append("non_outlier")
            row["verdict"] = "SCRAMBLED:" + ",".join(bad) if bad else "consistent"
    except Exception as e:
        row.update(status="error:" + str(e)[:80].replace("\n", " "), verdict="error")
    w.writerow([row.get(k, "") for k in cols]); f.flush()
    time.sleep(2)
