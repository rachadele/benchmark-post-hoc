#!/usr/bin/env python
"""sc-manuscript supplementary figure: does a confidence threshold catch author-unlabeled mouse cells?

Redraws from result tables already in this repo (no pipeline runs):
  results/mus_musculus/confidence_distribution/confidence_roc.tsv          (A: unlabeled vs labeled cells called unknown)
  results/mus_musculus/confidence_distribution/confidence_distribution.tsv (A: pooled AUC per classifier)
  results/mus_musculus/cutoff_tradeoff/cutoff_tradeoff.tsv                 (B: labeled-cell subclass macro F1)
  results/mus_musculus/auc_vs_qc/auc_vs_qc.tsv, auc_vs_qc_correlation.tsv (C: per-study AUC vs UMI shift)
All come from the census-map-fixes_with_unlabeled_test runs (unsplit census-map-fixes mouse taxonomy,
500 reference cells per type, four references, 68 samples). Colours from
benchmark-post-hoc/manuscript_palette.tsv; style and layout QA from benchmark-post-hoc/figstyle.py.
Writes to results/mus_musculus/manuscript_figure/: fig_unlabeled_cutoff.png, layout_qa.json,
note_numbers.tsv (every number quoted in the supplementary note) and manifest.json.
"""
import argparse, datetime, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd

BPH = "/space/grp/rschwartz/rschwartz/benchmark-post-hoc"
sys.path.insert(0, BPH)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = f"{ROOT}/results/mus_musculus"
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=f"{R}/manuscript_figure")
args = ap.parse_args()
os.makedirs(args.outdir, exist_ok=True)

INPUTS = {k: f"{R}/{v}" for k, v in {
    "roc": "confidence_distribution/confidence_roc.tsv",
    "conf": "confidence_distribution/confidence_distribution.tsv",
    "trade": "cutoff_tradeoff/cutoff_tradeoff.tsv",
    "qc": "auc_vs_qc/auc_vs_qc.tsv",
    "corr": "auc_vs_qc/auc_vs_qc_correlation.tsv"}.items()}
INPUTS["palette"] = fs.PALETTE_TSV
INPUTS["figstyle"] = f"{BPH}/figstyle.py"
roc, conf, trade, qc, corr = (pd.read_csv(INPUTS[k], sep="\t") for k in ("roc", "conf", "trade", "qc", "corr"))

METHODS = ["scvi_rf", "scvi_knn", "seurat"]
COL, NAME = fs.METHOD_COLORS, fs.METHOD_NAMES
MARKS = {0.25: "o", 0.5: "s", 0.75: "^"}
TMAX = 0.75  # the benchmark's threshold range

# A and B read two runs of the same test (per-cell confidence of the cutoff 0.25 run; cutoff 0 run re-scored
# at each cutoff). Their unknown fractions must agree at the marked thresholds.
for m in METHODS:
    for c in MARKS:
        a = roc[(roc.method == m) & np.isclose(roc.cutoff, c)].iloc[0]
        b = trade[(trade.method == m) & np.isclose(trade.cutoff, c)].iloc[0]
        assert abs(a.frac_labeled_unknown - b.frac_labeled_unknown) < 1e-9, (m, c)
        assert abs(a.frac_unlabeled_unknown - b.frac_unlabeled_unknown) < 1e-9, (m, c)

fig = plt.figure(figsize=(fs.FULL_W, 85 * fs.MM))
gs = fig.add_gridspec(1, 3, left=0.105, right=0.99, bottom=0.24, top=0.72, wspace=0.5)
axA, axB, axC = (fig.add_subplot(gs[0, i]) for i in range(3))

# A: fraction of unlabeled (caught) vs labeled (lost) cells called unknown as the threshold rises
for m in METHODS:
    r = roc[roc.method == m]
    axA.plot(r.frac_labeled_unknown, r.frac_unlabeled_unknown, color=COL[m], lw=1.8)
    for c, mk in MARKS.items():
        t = r[np.isclose(r.cutoff, c)].iloc[0]
        axA.scatter(t.frac_labeled_unknown, t.frac_unlabeled_unknown, marker=mk, s=30, color=COL[m],
                    edgecolor="black", lw=0.5, zorder=3, clip_on=False)
axA.plot([0, 1], [0, 1], ls=":", color="#888888", lw=1)
axA.set(xlim=(0, 1), ylim=(0, 1), xticks=[0, 0.5, 1], yticks=[0, 0.5, 1])
axA.set_xlabel("Labeled cells\ncalled unknown")
axA.set_ylabel("Unlabeled cells\ncalled unknown")

# B: labeled-cell subclass macro F1 against the threshold
for m in METHODS:
    d = trade[(trade.method == m) & (trade.cutoff <= TMAX + 1e-9)]
    axB.plot(d.cutoff, d.mean_macro_f1, color=COL[m], lw=1.8)
    for c, mk in MARKS.items():
        t = d[np.isclose(d.cutoff, c)].iloc[0]
        axB.scatter(t.cutoff, t.mean_macro_f1, marker=mk, s=30, color=COL[m], edgecolor="black", lw=0.5, zorder=3, clip_on=False)
axB.set(xlim=(0, TMAX), ylim=(0.2, 0.9), xticks=[0, 0.25, 0.5, 0.75], yticks=[0.2, 0.4, 0.6, 0.8])
axB.set_xlabel("Threshold")
axB.set_ylabel("Labeled-cell\nmacro F1")

# C: per-study AUC against the UMI shift between unlabeled and labeled cells, OLS line per classifier
for m in METHODS:
    d = qc[qc.method == m]
    axC.scatter(d.umi_abs_log2, d.auc_unlabeled_lower, s=22, color=COL[m], edgecolor="white", lw=0.5, zorder=3)
    b1, b0 = np.polyfit(d.umi_abs_log2, d.auc_unlabeled_lower, 1)
    xs = np.array([0, d.umi_abs_log2.max()])
    axC.plot(xs, b0 + b1 * xs, color=COL[m], lw=1.2)
axC.axhline(0.5, ls=":", color="#888888", lw=1)
axC.set(ylim=(0.45, 1), yticks=[0.5, 0.75, 1], xlim=(0, 3.7), xticks=[0, 1, 2, 3])
axC.set_xlabel("UMI shift, unlabeled\nvs. labeled (|log2|)")
axC.set_ylabel("AUC per study")

for ax, s in zip((axA, axB, axC), "ABC"):
    pos = ax.get_position(); W, H = fig.get_size_inches()
    fs.letter(fig, pos.x0 * W - 0.62, pos.y1 * H + 0.22, s)

auc = conf[conf.study == "all"].set_index("method").auc_unlabeled_lower
h = [Line2D([], [], color=COL[m], lw=1.8, label=f"{NAME[m]} (AUC {auc[m]:.2f})") for m in METHODS]
h += [Line2D([], [], marker=mk, ls="", color="#777777", markeredgecolor="black", markeredgewidth=0.5, ms=6,
             label=f"Threshold {c}") for c, mk in MARKS.items()]
fig.legend(handles=h, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.0), columnspacing=1.2, handletextpad=0.4)

png = f"{args.outdir}/fig_unlabeled_cutoff.png"
qa = fs.save(fig, png, qa_json=f"{args.outdir}/layout_qa.json")

# Every number the supplementary note quotes, from the same tables.
rows = []
for m in METHODS:
    rows.append((m, "pooled_auc", auc[m]))
    ps = conf[(conf.method == m) & (conf.study != "all")].auc_unlabeled_lower
    rows += [(m, "study_auc_min", ps.min()), (m, "study_auc_max", ps.max())]
    for c in (0.0, 0.25, 0.5, 0.75):
        t = trade[(trade.method == m) & np.isclose(trade.cutoff, c)].iloc[0]
        rows += [(m, f"macro_f1_t{c}", t.mean_macro_f1), (m, f"frac_labeled_unknown_t{c}", t.frac_labeled_unknown),
                 (m, f"frac_unlabeled_unknown_t{c}", t.frac_unlabeled_unknown)]
    for q in ("umi_abs_log2", "genes_abs_log2", "mito_abs_diff"):
        k = corr[(corr.method == m) & (corr.qc_measure == q)].iloc[0]
        rows += [(m, f"pearson_r_{q}", k.pearson_r), (m, f"pearson_p_{q}", k.pearson_p_value),
                 (m, f"spearman_rho_{q}", k.spearman_rho), (m, f"spearman_p_{q}", k.p_value)]
t0 = trade[np.isclose(trade.cutoff, 0)]
rows += [("all", "n_queries", int(t0.queries.iloc[0])), ("all", "n_labeled_cells", int(t0.n_labeled.iloc[0])),
         ("all", "n_unlabeled_cells", int(t0.n_unlabeled.iloc[0])), ("all", "n_studies", int(qc.study.nunique()))]
g = qc[qc.method == "seurat"].set_index("study")
rows += [("all", f"umi_abs_log2_{s}", v) for s, v in g.umi_abs_log2.items()]
pd.DataFrame(rows, columns=["method", "quantity", "value"]).to_csv(f"{args.outdir}/note_numbers.tsv", sep="\t", index=False)


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
upstream = json.load(open(f"{R}/cutoff_tradeoff/manifest.json"))["data_version"]
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"upstream_rebuilt_dir": upstream["rebuilt_dir"], "upstream_eval_commit": upstream["eval_commit"],
                            "taxonomy": "census-map-fixes (unsplit mouse glutamatergic family)",
                            "per_cell_results": "census-map-fixes_with_unlabeled_test/mus_musculus/ratio_native/ref_500/cutoff_0.25"},
           "inputs": {p: sha(p) for p in INPUTS.values()}, "output_sha256": sha(png), "layout_qa": qa},
          open(f"{args.outdir}/manifest.json", "w"), indent=1)
print(json.dumps(qa))
