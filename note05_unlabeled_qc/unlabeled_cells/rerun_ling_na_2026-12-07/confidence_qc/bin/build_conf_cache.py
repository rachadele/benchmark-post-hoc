#!/usr/bin/env python
"""Read every prediction table confidence_qc.py needs ONCE and write a local per-cell confidence cache.

Run (tmux s4e_cache): PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/build_conf_cache.py
Paths come from bin/sources.py pred_files() (rebuild manifest and the original confidence_qc manifest; no listing of
/cosmos). Each file is read into memory once, hashed from those bytes and parsed from them, so NFS is hit once per file.
At most 8 reader threads. Per cell it keeps exactly what confidence_qc.load() returns:
  run (deployed | unlabeled), method, study, sample_id, cell_id, subclass, family, confidence, author_unlabeled.
deployed = variant "labeled"; unlabeled = variants "labeled_unlabeled_run" (author_unlabeled False) and "with_unlabeled".
For author-unlabeled cells subclass is the predicted subclass; family comes from the sibling predicted_meta table.
Writes results/conf_cache/<organism>.parquet and results/conf_cache/manifest.json (sha256 of every input file and its
mtime, sha256 of outputs, data_version, timestamps, and inputs whose hash differs from results/manifest.json of the
2026-12-09T14:27 confidence_qc run).
"""
import datetime, hashlib, io, json, os, sys, time
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sources import ORG, METHODS, REF, pred_files  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = f"{ROOT}/results/conf_cache"
PREV = f"{ROOT}/results/manifest.json"
NTHREADS = 8
INPUTS = {}  # path -> {sha256, mtime, bytes}


def fetch(p):
    """Read a file once; return parsed-from-memory bytes and record its hash."""
    st = os.stat(p)
    b = open(p, "rb").read()
    INPUTS[p] = {"sha256": hashlib.sha256(b).hexdigest(), "bytes": st.st_size,
                 "mtime": datetime.datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds")}
    return b


def sibling(f):
    return f.replace("/unlabeled_qc/", "/predicted_meta/").replace(".unlabeled_cells.0.0.tsv.gz", ".predictions.0.0.tsv.gz")


def read_one(job):
    """Same logic as confidence_qc.load(), one file."""
    org, run, method, study, f = job
    if run == "deployed":
        t = pd.read_csv(io.BytesIO(fetch(f)), sep="\t", compression="gzip", dtype={"sample_id": str, "cell_id": str},
                        usecols=["sample_id", "cell_id", "subclass", "family", "confidence"])
        t["author_unlabeled"] = False
    else:
        t = pd.read_csv(io.BytesIO(fetch(f)), sep="\t", compression="gzip", dtype={"sample_id": str, "cell_id": str},
                        usecols=["author_unlabeled", "sample_id", "cell_id", "subclass", "predicted_subclass", "confidence"])
        pm = sibling(f)
        fam = {}
        if os.path.exists(pm):
            p = pd.read_csv(io.BytesIO(fetch(pm)), sep="\t", compression="gzip",
                            usecols=["subclass", "family", "predicted_subclass", "predicted_family"])
            fam = {**dict(zip(p.predicted_subclass, p.predicted_family)), **dict(zip(p.subclass, p.family))}
        t["author_unlabeled"] = t.author_unlabeled.astype(str) == "True"
        t.loc[t.author_unlabeled, "subclass"] = t.loc[t.author_unlabeled, "predicted_subclass"]
        t["family"] = t.subclass.map(fam)
        t = t.drop(columns="predicted_subclass")
    return org, t.assign(run=run, method=method, study=study)


jobs = [(org, run, m, st, f) for org, o in ORG.items() for m in METHODS
        for run, sts in (("deployed", o["studies"]), ("unlabeled", o["unlabeled_studies"]))
        for st in sts for f in pred_files(org, run, m, st)]
print(f"{len(jobs)} prediction tables (+ predicted_meta siblings for the unlabeled run); {NTHREADS} threads", flush=True)
t0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
parts = {org: [] for org in ORG}
with ThreadPoolExecutor(NTHREADS) as ex:
    for i, (org, t) in enumerate(ex.map(read_one, jobs), 1):  # map keeps job order, so the cache order is deterministic
        parts[org].append(t)
        if i % 50 == 0 or i == len(jobs):
            print(f"{i}/{len(jobs)} files, {time.time() - t0:.0f} s", flush=True)

os.makedirs(OUT, exist_ok=True)
cols = ["run", "method", "study", "sample_id", "cell_id", "subclass", "family", "confidence", "author_unlabeled"]
outs = {}
for org, ts in parts.items():
    d = pd.concat(ts, ignore_index=True)[cols]
    for c in ["run", "method", "study", "subclass", "family"]: d[c] = d[c].astype("category")
    p = f"{OUT}/{org}.parquet"
    try:
        d.to_parquet(p, index=False)
    except Exception as e:  # never lose the 1.5 h read to a writer error
        print("parquet failed, writing tsv.gz:", e, flush=True)
        p = f"{OUT}/{org}.tsv.gz"; d.to_csv(p, sep="\t", index=False, compression="gzip")
    outs[p] = {"sha256": hashlib.sha256(open(p, "rb").read()).hexdigest(), "n_rows": len(d),
               "n_by_run_method": {f"{r}/{m}": int(n) for (r, m), n in d.groupby(["run", "method"], observed=True).size().items()}}
    print(org, len(d), "rows ->", p, flush=True)

prev = json.load(open(PREV))["inputs"] if os.path.exists(PREV) else {}
changed = [p for p in INPUTS if p in prev and prev[p] != INPUTS[p]["sha256"]]
print(f"inputs: {len(INPUTS)}; hash differs from {PREV}: {len(changed)}; absent there: {sum(p not in prev for p in INPUTS)}")
git = lambda *x: __import__("subprocess").run(["git", "-C", ROOT, *x], capture_output=True, text=True).stdout.strip()
json.dump({"started": start, "finished": datetime.datetime.now().isoformat(timespec="seconds"),
           "seconds": round(time.time() - t0), "script": os.path.abspath(__file__), "git_commit": git("rev-parse", "HEAD"),
           "data_version": {org: {"deployed": o["deployed"], "unlabeled": o["unlabeled"], "reference": REF,
                                  "ref_cells_per_type": 500, "cutoff": 0} for org, o in ORG.items()},
           "columns": cols, "outputs": outs, "n_inputs": len(INPUTS),
           "inputs_changed_vs_prev_manifest": changed, "inputs": INPUTS},
          open(f"{OUT}/manifest.json", "w"), indent=1)
print("CACHE_DONE", datetime.datetime.now().isoformat(timespec="seconds"), flush=True)
