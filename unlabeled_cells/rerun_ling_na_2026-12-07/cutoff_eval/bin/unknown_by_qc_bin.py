#!/usr/bin/env python
"""Are author-unlabeled cells called unknown more often than labeled cells of the same sequencing depth?

Run: part of main.nf; standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/unknown_by_qc_bin.py
  --organism <org> --results <score cutoff dir holding <method>/<study>/<ref>/<query>/unlabeled_qc/*.unlabeled_cells.*.tsv.gz>
Reads the per-cell tables (labeled and author-unlabeled cells, with confidence, total_counts and pct_counts_mito; written
by classify_all.py write_unlabeled_unknown_rates; confidence does not depend on the cutoff of the run). Only studies with
both groups are used. Within each study, every distinct cell (sample_id, cell_id) is put in a quantile bin of total UMI
counts (--bins, by rank so ties split) and, separately, of percent mitochondrial reads. A cell is unknown at threshold t
when confidence <= t, as in the pipeline. Writes unknown_by_qc_bin.tsv (method, qc measure, bin, group, cells, cells
unknown, fraction unknown, median QC value of the bin; pooled over studies, references and queries),
unknown_by_qc_bin_summary.tsv (per method and measure: overall unknown fraction of each group, the gap between them, and
the mean within-bin gap; bins weigh equally) and manifest.json to --outdir.
"""
import argparse, datetime, glob, hashlib, json, os, subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd

METHODS = ["scvi_knn", "scvi_rf", "seurat"]
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--organism", required=True)
ap.add_argument("--results", required=True)
ap.add_argument("--studies", nargs="*", default=None)
ap.add_argument("--bins", type=int, default=10)
ap.add_argument("--threshold", type=float, default=0.5)
ap.add_argument("--outdir", default=None)
a = ap.parse_args()
a.outdir = a.outdir or f"{ROOT}/results/{a.organism}/unknown_by_qc_bin"
os.makedirs(a.outdir, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def load(task):
    m, f = task
    d = pd.read_csv(f, sep="\t", usecols=["author_unlabeled", "sample_id", "cell_id", "confidence", "total_counts", "pct_counts_mito"])
    return d.assign(method=m, study=os.path.relpath(f, a.results).split("/")[1], file=f)


tasks = [(m, f) for m in METHODS for f in sorted(glob.glob(f"{a.results}/{m}/*/*/*/unlabeled_qc/*.unlabeled_cells.*.tsv.gz"))]
if a.studies:
    tasks = [t for t in tasks if os.path.relpath(t[1], a.results).split("/")[1] in a.studies]
with ThreadPoolExecutor(16) as ex:
    cells = pd.concat(list(ex.map(load, tasks)), ignore_index=True)
cells["unlabeled"] = cells["author_unlabeled"].astype(str) == "True"
both = cells.groupby("study")["unlabeled"].agg(lambda x: 0 < x.sum() < len(x))
cells = cells[cells.study.isin(both[both].index)]

MEASURES = {"umi": "total_counts", "pct_mito": "pct_counts_mito"}
for name, col in MEASURES.items():
    u = cells.drop_duplicates(["study", "sample_id", "cell_id"])[["study", "sample_id", "cell_id", col]].copy()
    u[f"bin_{name}"] = u.groupby("study")[col].transform(lambda x: pd.qcut(x.rank(method="first"), a.bins, labels=False) + 1)
    cells = cells.merge(u[["study", "sample_id", "cell_id", f"bin_{name}"]], on=["study", "sample_id", "cell_id"], how="left")
cells["unknown"] = cells["confidence"] <= a.threshold

rows, summ = [], []
for name, col in MEASURES.items():
    g = cells.groupby(["method", f"bin_{name}", "unlabeled"]).agg(cells=("unknown", "size"), cells_unknown=("unknown", "sum"),
                                                                 median_qc=(col, "median")).reset_index().rename(columns={f"bin_{name}": "bin"})
    g["frac_unknown"] = g.cells_unknown / g.cells
    g.insert(1, "qc_measure", name)
    g["group"] = np.where(g.unlabeled, "author_unlabeled", "labeled")
    rows.append(g.drop(columns="unlabeled"))
    for m in METHODS:
        d = g[g.method == m].pivot(index="bin", columns="group", values="frac_unknown")
        o = cells[cells.method == m].groupby("unlabeled").unknown.mean()
        summ.append({"method": m, "qc_measure": name, "threshold": a.threshold, "n_studies": cells.study.nunique(),
                     "frac_unknown_labeled": o[False], "frac_unknown_unlabeled": o[True], "overall_gap": o[True] - o[False],
                     "mean_within_bin_gap": (d.author_unlabeled - d.labeled).mean(),
                     "min_within_bin_gap": (d.author_unlabeled - d.labeled).min(), "max_within_bin_gap": (d.author_unlabeled - d.labeled).max()})
pd.concat(rows).to_csv(f"{a.outdir}/unknown_by_qc_bin.tsv", sep="\t", index=False)
s = pd.DataFrame(summ)
s.to_csv(f"{a.outdir}/unknown_by_qc_bin_summary.tsv", sep="\t", index=False)

git = lambda *x: subprocess.run(["git", "-C", ROOT, *x], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"organism": a.organism, "results_dir": a.results, "studies": sorted(cells.study.unique()),
                            "bins": a.bins, "threshold": a.threshold},
           "n_files": len(tasks), "inputs": {t[1]: sha(t[1]) for t in tasks}}, open(f"{a.outdir}/manifest.json", "w"), indent=1)
print(s.round(3).to_string())
