#!/usr/bin/env python
"""Does a sample's labeled-cell F1 follow how much of the sample the authors left unlabeled?

Run: part of main.nf; standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/unlabeled_fraction_vs_f1.py
  --organism mus_musculus --h5ad <native-ratio query h5ad dir> --rebuilt <rebuilt_cutoffs dir> [--studies ...]
x: per query sample, the fraction of the authors' cells (the native-ratio query h5ad, every cell Gemma has for the sample)
that are author-unlabeled (obs column author_unlabeled). y: labeled-cell subclass macro F1 at cutoff 0 from
rebuilt_metrics.tsv, averaged over the references of that run (500 reference cells per type; unlabeled cells are not
scored). Writes unlabeled_fraction_vs_f1.tsv (method, study, query, n_cells, n_unlabeled, frac_unlabeled, n_references,
mean_macro_f1), unlabeled_fraction_vs_f1_correlation.tsv (Spearman rho and p, OLS slope and intercept, n samples, per
method), unlabeled_fraction_vs_f1.png (one panel per method) and manifest.json to --outdir.
"""
import argparse, datetime, glob, hashlib, json, os, subprocess
import h5py, numpy as np, pandas as pd
from scipy.stats import spearmanr
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

METHODS = ["scvi_knn", "scvi_rf", "seurat"]
MCOLORS = {"scvi_rf": "#0072B2", "scvi_knn": "#E69F00", "seurat": "#009E73"}  # benchmark-post-hoc/manuscript_palette.tsv
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--organism", required=True)
ap.add_argument("--h5ad", required=True, help="dir of <study>/<query>.h5ad native-ratio query files")
ap.add_argument("--rebuilt", required=True, help="rebuilt_cutoffs dir (rebuilt_metrics.tsv)")
ap.add_argument("--studies", nargs="*", default=None, help="restrict to these studies (default: all in --rebuilt)")
ap.add_argument("--outdir", default=None)
ap.add_argument("--figdir", default=None)
a = ap.parse_args()
a.outdir = a.outdir or f"{ROOT}/results/{a.organism}/unlabeled_fraction_vs_f1"
a.figdir = a.figdir or f"{a.outdir}/figures"
os.makedirs(a.outdir, exist_ok=True); os.makedirs(a.figdir, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def unlabeled(path):
    with h5py.File(path, "r") as f:
        g = f["obs"]["author_unlabeled"]
        if isinstance(g, h5py.Group):  # categorical
            cats = [c.decode() if isinstance(c, bytes) else str(c) for c in g["categories"][()]]
            v = np.array(cats, dtype=object)[g["codes"][()]]
            v = np.array([str(x) == "True" for x in v])
        else:
            v = g[()].astype(bool)
    return len(v), int(v.sum())


mp = f"{a.rebuilt}/rebuilt_metrics.tsv"
m = pd.read_csv(mp, sep="\t")
m = m[(m.key == "subclass") & np.isclose(m.cutoff, 0)]
if a.studies:
    m = m[m.study.isin(a.studies)]
f1 = m.groupby(["method", "study", "query"]).agg(n_references=("reference", "nunique"), mean_macro_f1=("macro_f1", "mean")).reset_index()

inputs, frac = {mp: sha(mp)}, []
for (study, query) in f1[["study", "query"]].drop_duplicates().itertuples(index=False):
    p = f"{a.h5ad}/{study}/{query}.h5ad"
    n, u = unlabeled(p)
    inputs[p] = sha(p)
    frac.append({"study": study, "query": query, "n_cells": n, "n_unlabeled": u, "frac_unlabeled": u / n})
t = pd.DataFrame(frac).merge(f1, on=["study", "query"])[["method", "study", "query", "n_cells", "n_unlabeled", "frac_unlabeled", "n_references", "mean_macro_f1"]]
t.to_csv(f"{a.outdir}/unlabeled_fraction_vs_f1.tsv", sep="\t", index=False)

rows = []
for meth in METHODS:
    d = t[(t.method == meth) & t.mean_macro_f1.notna()]
    rho, p = spearmanr(d.frac_unlabeled, d.mean_macro_f1)
    b1, b0 = np.polyfit(d.frac_unlabeled, d.mean_macro_f1, 1)
    rows.append({"method": meth, "n_samples": len(d), "n_studies": d.study.nunique(), "spearman_rho": rho, "p_value": p, "ols_slope": b1, "ols_intercept": b0})
c = pd.DataFrame(rows)
c.to_csv(f"{a.outdir}/unlabeled_fraction_vs_f1_correlation.tsv", sep="\t", index=False)

fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True)
for ax, meth in zip(axes, METHODS):
    d = t[t.method == meth]; k = c.set_index("method").loc[meth]
    ax.scatter(d.frac_unlabeled, d.mean_macro_f1, s=18, color=MCOLORS[meth])
    xs = np.array([0, d.frac_unlabeled.max()]); ax.plot(xs, k.ols_intercept + k.ols_slope * xs, color=MCOLORS[meth])
    ax.set_title(f"{meth}: rho {k.spearman_rho:.2f}, p {k.p_value:.2g}, n {int(k.n_samples)}", fontsize=11)
    ax.set_xlabel("fraction of sample author-unlabeled"); ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("labeled-cell subclass macro F1\n(cutoff 0, mean over references)")
fig.tight_layout(); fig.savefig(f"{a.figdir}/unlabeled_fraction_vs_f1.png", dpi=200); plt.close(fig)

git = lambda *x: subprocess.run(["git", "-C", ROOT, *x], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"organism": a.organism, "rebuilt_dir": a.rebuilt, "h5ad_dir": a.h5ad, "studies": a.studies,
                            "rebuilt_manifest_sha256": sha(f"{a.rebuilt}/manifest.json")},
           "n_files": len(inputs), "inputs": inputs}, open(f"{a.outdir}/manifest.json", "w"), indent=1)
print(c.round(3).to_string())
