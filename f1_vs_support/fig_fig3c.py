#!/usr/bin/env python
"""sc-manuscript Figure 3C: per-sample subclass F1 of the scVI random forest against cells of the type in the sample, stacked
under Figure 3 panels A-B.

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python fig_fig3c.py --ab <panels A-B png>
Reads f1_vs_support_points.tsv.gz and f1_vs_support_spearman.tsv (from f1_vs_support.py; Figure 3's setting: scVI random
forest, aggregated reference, 500 reference cells per type, threshold 0, subclass key, one point per query sample x label).
Cells per sample are binned on a log2 scale (1, 2-3, 4-7, ..., 64-100); lines are the median F1 per bin and bands the
interquartile range, human solid and mouse dashed (as in Figure 2), in the scVI RF colour; bins with fewer than 10 points
are not drawn. The legend gives each organism's Spearman rho over all points. Panel C is drawn at the width and dpi of
panels A-B and stacked under them. Writes fig_fig3c.png (panel C), fig3_combined.png, fig_layout_qa.json and
manifest_fig.json here.
"""
import argparse, datetime, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--ab", required=True, help="Figure 3 panels A-B PNG")
a = ap.parse_args()

top = Image.open(a.ab).convert("RGB")
dpi = round(Image.open(a.ab).info.get("dpi", (300, 300))[0])
W = top.width / dpi
H = 62 * fs.MM
ORGS = [("homo_sapiens", "Human", "-"), ("mus_musculus", "Mouse", "--")]
EDGES = np.array([1, 2, 4, 8, 16, 32, 64, 101])
pts = pd.read_csv(f"{HERE}/f1_vs_support_points.tsv.gz", sep="\t")
pts = pts[pts.method == "scvi_rf"]
rho = pd.read_csv(f"{HERE}/f1_vs_support_spearman.tsv", sep="\t")
rho = rho[(rho.subsample_ref.astype(str) == "500") & (rho.predictor == "support") & (rho.method == "scvi_rf")].set_index("organism").rho
c = fs.color("scVI RF", "classifier")

fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0.11, 0.24, 0.5, 0.66])
for k, (org, oname, ls) in enumerate(ORGS):
    g = pts[pts.organism == org]
    b = np.digitize(g.support, EDGES) - 1
    r = np.array([(np.sqrt(EDGES[i] * (EDGES[i + 1] - 1)) * 1.05 ** (2 * k - 1), g.f1_score[b == i].median(),
                   g.f1_score[b == i].quantile(.25), g.f1_score[b == i].quantile(.75))
                  for i in range(len(EDGES) - 1) if (b == i).sum() >= 10])
    ax.fill_between(r[:, 0], r[:, 2], r[:, 3], color=c, alpha=0.15 if k == 0 else 0.3, lw=0)
    ax.plot(r[:, 0], r[:, 1], ls, marker="o", color=c, ms=4, lw=1.5,
            label=f"{oname} (ρ = {rho[org]:.2f})".replace("-", "−"))
ax.set_xscale("log")
ax.set_xlim(0.8, 140)
ax.set_xticks([1, 3, 10, 30, 100]); ax.set_xticklabels(["1", "3", "10", "30", "100"])
ax.set_ylim(0, 1.02); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"])
ax.set_xlabel("Cells of the type in the sample")
ax.set_ylabel("Subclass F1")
ax.legend(loc="center left", bbox_to_anchor=(1.03, 0.5), title="scVI RF", alignment="left")
fig.text(0.005, 0.97, "C", fontsize=fs.LET, fontweight="bold", va="top")
pc = f"{HERE}/fig_fig3c.png"
fs.save(fig, pc, qa_json=f"{HERE}/fig_layout_qa.json", title_axes=[ax], dpi=dpi)

bot = Image.open(pc).convert("RGB")
resized = bot.width != top.width
if resized:
    bot = bot.resize((top.width, round(bot.height * top.width / bot.width)), Image.LANCZOS)
out = Image.new("RGB", (top.width, top.height + bot.height), "white")
out.paste(top, (0, 0)); out.paste(bot, (0, top.height))
comb = f"{HERE}/fig3_combined.png"
out.save(comb, dpi=(dpi, dpi))


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""): h.update(blk)
    return h.hexdigest()


git = subprocess.run(["git", "-C", HERE, "rev-parse", "--short=12", "HEAD"], capture_output=True, text=True).stdout.strip()
ins = [f"{HERE}/f1_vs_support_points.tsv.gz", f"{HERE}/f1_vs_support_spearman.tsv", a.ab]
json.dump({"script": "f1_vs_support/fig_fig3c.py", "git_commit": git, "data_version": "census 2024-07-01",
           "run_at": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
           "inputs": {p: sha(p) for p in ins}, "outputs": {p: sha(p) for p in (pc, comb)}, "panel_c_resized": resized},
          open(f"{HERE}/manifest_fig.json", "w"), indent=1)
print(comb)
