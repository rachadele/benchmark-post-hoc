#!/usr/bin/env python
"""sc-manuscript Figure S3C: per-sample subclass F1 against cells of the type in the sample, and the combined Figure S3.

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python fig_f1_vs_support.py --s3 <panels A-B png>
Reads f1_vs_support_points.tsv.gz and f1_vs_support_spearman.tsv (from f1_vs_support.py; deployed setting: aggregated
reference, 500 reference cells per type, threshold 0, subclass key, one point per query sample x label). Cells per sample
are binned on a log2 scale (1, 2-3, 4-7, ..., 64-100); lines are the median F1 per bin and bands the interquartile range,
by classifier; bins with fewer than 10 points are not drawn. The legend gives each classifier's Spearman rho over all points.
Panel C is drawn at 183 mm width and stacked under panels A-B (plot_celltype_cutoff_heatmap.py output, same width at
600 dpi). Writes fig_f1_vs_support.png (panel C), fig_s3_combined.png, fig_layout_qa.json and manifest_fig.json here.
"""
import argparse, datetime, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--s3", required=True, help="Figure S3 panels A-B PNG")
a = ap.parse_args()

METHODS = [("scvi_rf", "scVI RF"), ("scvi_knn", "scVI kNN"), ("seurat", "Seurat")]
ORGS = [("homo_sapiens", "Human"), ("mus_musculus", "Mouse")]
EDGES = np.array([1, 2, 4, 8, 16, 32, 64, 101])
pts = pd.read_csv(f"{HERE}/f1_vs_support_points.tsv.gz", sep="\t")
rho = pd.read_csv(f"{HERE}/f1_vs_support_spearman.tsv", sep="\t")
rho = rho[(rho.subsample_ref.astype(str) == "500") & (rho.predictor == "support")].set_index(["organism", "method"]).rho

fig, axes = plt.subplots(1, 2, figsize=(fs.FULL_W, 70 * fs.MM), sharey=True)
fig.subplots_adjust(left=0.09, right=0.975, bottom=0.2, top=0.88, wspace=0.08)
for ax, (org, oname) in zip(axes, ORGS):
    d = pts[pts.organism == org]
    for k, (m, mname) in enumerate(METHODS):
        g = d[d.method == m]
        b = np.digitize(g.support, EDGES) - 1
        rows = []
        for i in range(len(EDGES) - 1):
            f = g.f1_score[b == i]
            if len(f) >= 10:
                rows.append((np.sqrt(EDGES[i] * (EDGES[i + 1] - 1)) * 1.06 ** (k - 1), f.median(), f.quantile(.25), f.quantile(.75)))
        r = np.array(rows)
        c = fs.color(mname, "classifier")
        ax.fill_between(r[:, 0], r[:, 2], r[:, 3], color=c, alpha=0.18, lw=0)
        ax.plot(r[:, 0], r[:, 1], "-o", color=c, ms=4, lw=1.5, label=f"{mname} (ρ = {rho[(org, m)]:.2f})".replace("-", "−"))
    ax.set_xscale("log")
    ax.set_xlim(0.8, 140); ax.set_xticks([1, 3, 10, 30, 100]); ax.set_xticklabels(["1", "3", "10", "30", "100"])
    ax.set_ylim(0, 1.02)
    ax.set_title(oname, fontsize=fs.AX)
    ax.set_xlabel("Cells of the type in the sample")
    ax.legend(loc="lower right", handlelength=1.2, borderaxespad=0.2)
axes[0].set_ylabel("Subclass F1")
fig.text(0.005, 0.97, "C", fontsize=fs.LET, fontweight="bold", va="top")
pc = f"{HERE}/fig_f1_vs_support.png"
qa = fs.save(fig, pc, qa_json=f"{HERE}/fig_layout_qa.json", title_axes=list(axes))

top, bot = Image.open(a.s3).convert("RGB"), Image.open(pc).convert("RGB")
if bot.width != top.width:
    bot = bot.resize((top.width, round(bot.height * top.width / bot.width)), Image.LANCZOS)
out = Image.new("RGB", (top.width, top.height + bot.height), "white")
out.paste(top, (0, 0)); out.paste(bot, (0, top.height))
comb = f"{HERE}/fig_s3_combined.png"
out.save(comb, dpi=(600, 600))


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""): h.update(blk)
    return h.hexdigest()


git = subprocess.run(["git", "-C", HERE, "rev-parse", "--short=12", "HEAD"], capture_output=True, text=True).stdout.strip()
ins = [f"{HERE}/f1_vs_support_points.tsv.gz", f"{HERE}/f1_vs_support_spearman.tsv", a.s3]
json.dump({"script": "f1_vs_support/fig_f1_vs_support.py", "git_commit": git, "data_version": "census 2024-07-01",
           "run_at": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
           "inputs": {p: sha(p) for p in ins}, "outputs": {p: sha(p) for p in (pc, comb)},
           "panel_c_resized": bot.size != Image.open(pc).size},
          open(f"{HERE}/manifest_fig.json", "w"), indent=1)
print(comb)
