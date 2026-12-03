#!/usr/bin/env python
"""Figure S4 curves restricted to studies that have author-unlabeled cells (drops Ling-2024 from human).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/s4_restricted_curves.py --organism <org>
Uses only studies whose per-cell tables hold both labeled and author-unlabeled cells, the same set as the AUC per study and
the Youden-optimal thresholds. From the per-cell top scores (unlabeled_qc/*.unlabeled_cells.*.tsv.gz of the score run;
mouse params.per_cell_results, human params.per_cell_results_human) it writes roc.tsv (fraction of labeled and of unlabeled
cells with confidence <= cutoff, 0 to 1 in steps of 0.01, pooled over studies, references and queries) and auc.tsv (pooled
AUC, P(unlabeled < labeled), ties count half, as in confidence_distribution.py). From rebuilt_metrics.tsv (rebuilt_dir in
cutoff_tradeoff/manifest.json) it writes f1_by_threshold.tsv (mean subclass macro F1 over the queries of those studies, as
in cutoff_tradeoff.py) and f1_change_vs_all_studies.tsv (difference from cutoff_tradeoff.tsv, which uses every study).
Outputs and manifest.json go to results/<organism>/s4_restricted/.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import argparse, datetime, glob, hashlib, json, os, subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from scipy.stats import rankdata

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PER_CELL = {"mus_musculus": f"{paths.NF_RESULTS}/census-map-fixes_with_unlabeled_test/mus_musculus/ratio_native/ref_500/cutoff_0.25",
            "homo_sapiens": f"{paths.NF_RESULTS}/human_unlabeled_paper_studies/gap_false/ref_500/cutoff_0"}
METHODS = ["scvi_knn", "scvi_rf", "seurat"]
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--organism", required=True)
ap.add_argument("--outdir", default=None)
a = ap.parse_args()
a.outdir = a.outdir or f"{ROOT}/results/{a.organism}/s4_restricted"
os.makedirs(a.outdir, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


base = PER_CELL[a.organism]
files = [(m, f) for m in METHODS for f in sorted(glob.glob(f"{base}/{m}/*/*/*/unlabeled_qc/*.unlabeled_cells.*.tsv.gz"))]
load = lambda t: pd.read_csv(t[1], sep="\t", usecols=["author_unlabeled", "confidence"]).assign(method=t[0], study=os.path.relpath(t[1], base).split("/")[1])
with ThreadPoolExecutor(16) as ex:
    cells = pd.concat(list(ex.map(load, files)), ignore_index=True)
cells["unl"] = cells.author_unlabeled.astype(str) == "True"
keep = cells.groupby("study").unl.agg(lambda x: 0 < x.sum() < len(x))
studies = sorted(keep[keep].index)
dropped = sorted(keep[~keep].index)
cells = cells[cells.study.isin(studies)]

roc, auc = [], []
cut = np.round(np.arange(0, 1.0001, 0.01), 2)
for m, d in cells.groupby("method"):
    lab, unl = d.confidence[~d.unl].values, d.confidence[d.unl].values
    ls, us = np.sort(lab), np.sort(unl)
    roc.append(pd.DataFrame({"method": m, "cutoff": cut, "frac_labeled_unknown": np.searchsorted(ls, cut, side="right") / len(ls),
                             "frac_unlabeled_unknown": np.searchsorted(us, cut, side="right") / len(us)}))
    r = rankdata(np.r_[unl, lab])
    auc.append({"method": m, "n_labeled": len(lab), "n_unlabeled": len(unl), "n_studies": len(studies),
                "auc_unlabeled_lower": 1 - (r[:len(unl)].sum() - len(unl) * (len(unl) + 1) / 2) / (len(unl) * len(lab))})
pd.concat(roc).to_csv(f"{a.outdir}/roc.tsv", sep="\t", index=False)
pd.DataFrame(auc).to_csv(f"{a.outdir}/auc.tsv", sep="\t", index=False)

rb = json.load(open(f"{ROOT}/results/{a.organism}/cutoff_tradeoff/manifest.json"))["data_version"]["rebuilt_dir"]
mp = f"{rb}/rebuilt_metrics.tsv"
mt = pd.read_csv(mp, sep="\t", usecols=["method", "study", "query", "key", "cutoff", "macro_f1"])
mt = mt[mt.key == "subclass"]
f1 = mt[mt.study.isin(studies)].groupby(["method", "cutoff"]).agg(queries=("query", "size"), mean_macro_f1=("macro_f1", "mean")).reset_index()
f1.to_csv(f"{a.outdir}/f1_by_threshold.tsv", sep="\t", index=False)
allf = pd.read_csv(f"{ROOT}/results/{a.organism}/cutoff_tradeoff/cutoff_tradeoff.tsv", sep="\t")[["method", "cutoff", "mean_macro_f1"]]
ch = f1.merge(allf, on=["method", "cutoff"], suffixes=("", "_all_studies"))
ch["change"] = ch.mean_macro_f1 - ch.mean_macro_f1_all_studies
ch.to_csv(f"{a.outdir}/f1_change_vs_all_studies.tsv", sep="\t", index=False)

git = lambda *x: subprocess.run(["git", "-C", ROOT, *x], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"organism": a.organism, "per_cell": base, "rebuilt_dir": rb, "studies": studies, "dropped_no_unlabeled": dropped},
           "n_files": len(files) + 1, "inputs": {f: sha(f) for _, f in files} | {mp: sha(mp)}}, open(f"{a.outdir}/manifest.json", "w"), indent=1)
print("studies", studies, "dropped", dropped)
print(pd.DataFrame(auc).round(4).to_string())
print(ch[ch.cutoff.isin([0.0, 0.25, 0.5, 0.75, 0.95])].round(4).to_string())
