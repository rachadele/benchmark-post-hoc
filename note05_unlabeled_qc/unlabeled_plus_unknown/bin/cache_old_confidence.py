#!/usr/bin/env python
"""Read the per-cell confidence tables behind Figure S4 (current grouping) once into nf/cache/old_<organism>.parquet.
File list: fastlist.unlabeled_files (rebuild manifests, no /cosmos listing), as cutoff_eval/bin/optimal_threshold.py."""
import datetime, io, json, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from common import *
sys.path.insert(0, str(WS / "benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/bin"))
from fastlist import unlabeled_files
R = "/cosmos/data/nextflow-eval-pipeline/results"
PER_CELL = {"mus_musculus": f"{R}/census-map-fixes_with_unlabeled_test/mus_musculus/ratio_native/ref_500/cutoff_0.25",
            "homo_sapiens": f"{R}/human_unlabeled_paper_studies_ling_na_2026-12-07/gap_false/ref_500/cutoff_0"}
org = sys.argv[1]; base = PER_CELL[org]
def one(t):
    m, f = t; b = open(f, "rb").read()
    d = pd.read_csv(io.BytesIO(b), sep="\t", compression="gzip", usecols=["author_unlabeled", "sample_id", "cell_id", "subclass", "confidence"], dtype={"sample_id": str, "cell_id": str, "author_unlabeled": str})
    st, ref, q = f[len(base) + 1:].split("/")[1:4]
    return d.assign(method=m, study=st, reference=ref, query=q), (f, hashlib.sha256(b).hexdigest())
tasks = [(m, f) for m in ("scvi_rf", "scvi_knn", "seurat") for f in unlabeled_files(base, m)]
print(len(tasks), "files", flush=True); parts, inp = [], {}
with ThreadPoolExecutor(3) as ex:
    for i, (d, (f, h)) in enumerate(ex.map(one, tasks)):
        parts.append(d); inp[f] = h
        if i % 500 == 0: print(i, datetime.datetime.now().isoformat(timespec="seconds"), flush=True)
c = pd.concat(parts, ignore_index=True); c["unlabeled"] = c.pop("author_unlabeled") == "True"
for k in ("method", "study", "reference", "query", "subclass"): c[k] = c[k].astype("category")
o = OUT / "nf/cache"; o.mkdir(exist_ok=True); c.to_parquet(o / f"old_{org}.parquet", index=False)
json.dump({"timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"), "data_version": base, "inputs": inp}, open(o / f"old_{org}.manifest.json", "w"), indent=1)
print("DONE", len(c), c.groupby(["method", "study"], observed=True).unlabeled.agg(["size", "sum"]).to_string())
