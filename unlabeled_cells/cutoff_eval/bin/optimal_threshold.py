#!/usr/bin/env python
"""Is there one right confidence threshold? ROC-optimal threshold per study and classifier (draft for Rachel).

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/optimal_threshold.py [--png P] [--outdir D]
Per-cell top scores come from the score tables that list labeled and author-unlabeled cells (unlabeled_qc/*.unlabeled_cells.*.tsv.gz;
confidence does not depend on the run's cutoff): mouse params.per_cell_results, human params.per_cell_results_human (nextflow.config).
Cells are pooled over references and queries of a study, as for the AUC in confidence_distribution. A cell is unknown when
confidence <= t. For each study and classifier with both groups (Ling-2024 has no unlabeled cells and drops out), t is chosen
over every observed score to maximise Youden's J = TPR - FPR, where TPR is the fraction of unlabeled and FPR the fraction of
labeled cells with confidence <= t. The labeled-cell subclass macro F1 at t is interpolated linearly between the 0.05-step
thresholds of the rebuilt metrics (mean over queries; rebuilt_dir in results/<organism>/cutoff_tradeoff/manifest.json), and F1
at threshold 0 is given for comparison. Writes optimal_threshold.tsv and manifest_optimal_threshold.json to --outdir and the
figure to --png.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import argparse, datetime, glob, hashlib, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd

BPH = f"{paths.WORKSPACE}/benchmark-post-hoc"
sys.path.insert(0, BPH)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PER_CELL = {"mus_musculus": f"{paths.NF_RESULTS}/census-map-fixes_with_unlabeled_test/mus_musculus/ratio_native/ref_500/cutoff_0.25",
            "homo_sapiens": f"{paths.NF_RESULTS}/human_unlabeled_paper_studies/gap_false/ref_500/cutoff_0"}
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--outdir", default=f"{ROOT}/results/manuscript_figure")
ap.add_argument("--png", default=f"{paths.WORKSPACE}/sc-manuscript/assets/images/drafts/optimal_threshold.png")
a = ap.parse_args()
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
ORGS = {"homo_sapiens": "Human", "mus_musculus": "Mouse"}
SHAPE = {"homo_sapiens": "D", "mus_musculus": "o"}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def load(task):
    o, m, f = task
    d = pd.read_csv(f, sep="\t", usecols=["author_unlabeled", "confidence"])
    return d.assign(organism=o, method=m, study=os.path.relpath(f, PER_CELL[o]).split("/")[1])


def youden(conf, unl):
    """Threshold over observed scores maximising TPR - FPR for the rule confidence <= t."""
    order = np.argsort(conf, kind="mergesort")
    c, u = conf[order], unl[order]
    tp, fp = np.cumsum(u), np.cumsum(~u)
    last = np.r_[c[1:] != c[:-1], True]  # cells with equal scores go together
    tpr, fpr = tp[last] / u.sum(), fp[last] / (~u).sum()
    j = tpr - fpr
    i = int(np.argmax(j))
    return c[last][i], tpr[i], fpr[i], j[i]


inputs = {}
tasks = [(o, m, f) for o in ORGS for m in METHODS for f in sorted(glob.glob(f"{PER_CELL[o]}/{m}/*/*/*/unlabeled_qc/*.unlabeled_cells.*.tsv.gz"))]
with ThreadPoolExecutor(16) as ex:
    cells = pd.concat(list(ex.map(load, tasks)), ignore_index=True)
for t in tasks:
    inputs[t[2]] = sha(t[2])
cells["unl"] = cells.author_unlabeled.astype(str) == "True"

f1 = {}
for o in ORGS:
    r = json.load(open(f"{ROOT}/results/{o}/cutoff_tradeoff/manifest.json"))["data_version"]["rebuilt_dir"]
    p = f"{r}/rebuilt_metrics.tsv"; inputs[p] = sha(p)
    mt = pd.read_csv(p, sep="\t", usecols=["method", "study", "key", "cutoff", "macro_f1"])
    f1[o] = mt[mt.key == "subclass"].groupby(["method", "study", "cutoff"]).macro_f1.mean()

rows = []
for (o, m, s), d in cells.groupby(["organism", "method", "study"]):
    if not (0 < d.unl.sum() < len(d)):
        continue
    t, tpr, fpr, j = youden(d.confidence.values, d.unl.values)
    g = f1[o].loc[(m, s)]
    rows.append({"organism": o, "method": m, "study": s, "n_labeled": int((~d.unl).sum()), "n_unlabeled": int(d.unl.sum()),
                 "optimal_threshold": t, "tpr_unlabeled_unknown": tpr, "fpr_labeled_unknown": fpr, "youden_j": j,
                 "macro_f1_t0": g.loc[0.0], "macro_f1_at_optimum": np.interp(t, g.index.values, g.values)})
tab = pd.DataFrame(rows)
os.makedirs(a.outdir, exist_ok=True)
tab.to_csv(f"{a.outdir}/optimal_threshold.tsv", sep="\t", index=False)

# Figure: one axis; groups by classifier and organism, three adjacent boxes per group (optimal threshold, labeled cells
# called unknown at it, labeled-cell macro F1 at it), told apart by grey shade. Boxes: quartiles and median; whiskers: range.
from matplotlib.patches import Patch  # noqa: E402
NAME = fs.METHOD_NAMES
METRICS = [("optimal_threshold", "Optimal threshold", "#FFFFFF"), ("fpr_labeled_unknown", "Labeled cells called unknown", "#BBBBBB"),
           ("macro_f1_at_optimum", "Labeled-cell macro F1", "#555555")]
fig, ax = plt.subplots(figsize=(fs.FULL_W, 85 * fs.MM))
fig.subplots_adjust(left=0.11, right=0.99, bottom=0.18, top=0.80)
x0, ticks, labels, centers = 0.0, [], [], []
for m in METHODS:
    xs = []
    for o in ORGS:
        for k, (col, lab, shade) in enumerate(METRICS):
            d = tab[(tab.method == m) & (tab.organism == o)][col].values
            bp = ax.boxplot([d], positions=[x0 + k * 0.8], widths=0.65, whis=(0, 100), showfliers=False, patch_artist=True,
                            medianprops={"color": "black" if shade != "#555555" else "white", "lw": 1.6},
                            boxprops={"lw": 0.8}, whiskerprops={"lw": 0.8}, capprops={"lw": 0.8})
            bp["boxes"][0].set_facecolor(shade)
        ticks.append(x0 + 0.8); labels.append(ORGS[o]); xs.append(x0 + 0.8)
        x0 += 3.0
    centers.append((np.mean(xs), m))
    ax.axvline(x0 - 0.6, color="#dddddd", lw=0.8) if m != METHODS[-1] else None
    x0 += 0.6
ax.set_xticks(ticks); ax.set_xticklabels(labels)
ax.tick_params(axis="x", length=0)
for c, m in centers:
    ax.text(c, -0.12, NAME[m], ha="center", va="top", fontsize=fs.AX, transform=ax.get_xaxis_transform())
ax.set_xlim(-0.7, x0 - 0.9); ax.set_ylim(0, 1.02); ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.set_ylabel("Value at the\noptimal threshold")
n = tab.groupby("organism").study.nunique()
h = [Patch(facecolor=shade, edgecolor="black", lw=0.8, label=lab) for _, lab, shade in METRICS]
fig.legend(handles=h, loc="upper center", ncol=3, bbox_to_anchor=(0.53, 1.0), columnspacing=1.5, handletextpad=0.5)
fig.text(0.53, 0.885, f"One value per study: human {n['homo_sapiens']} studies, mouse {n['mus_musculus']} studies", ha="center", va="top", fontsize=fs.TXT)
qa = fs.save(fig, a.png, qa_json=f"{a.outdir}/layout_qa_optimal_threshold.json")

git = lambda *x: subprocess.run(["git", "-C", ROOT, *x], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"per_cell": PER_CELL, "taxonomy": "annotation-benchmark main (split mouse glutamatergic family)"},
           "n_files": len(inputs), "inputs": inputs, "output": a.png, "output_sha256": sha(a.png), "layout_qa": qa},
          open(f"{a.outdir}/manifest_optimal_threshold.json", "w"), indent=1)
s = tab.groupby(["method", "organism"]).agg(n=("study", "size"), t_min=("optimal_threshold", "min"), t_median=("optimal_threshold", "median"),
                                            t_max=("optimal_threshold", "max"), t_iqr=("optimal_threshold", lambda x: x.quantile(.75) - x.quantile(.25)),
                                            fpr_median=("fpr_labeled_unknown", "median"), tpr_median=("tpr_unlabeled_unknown", "median"),
                                            f1_opt_median=("macro_f1_at_optimum", "median"), f1_t0_median=("macro_f1_t0", "median"))
print(s.round(3).to_string()); print(json.dumps(qa))
