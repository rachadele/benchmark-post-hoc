#!/usr/bin/env python
"""sc-manuscript Figure S4: does a confidence threshold catch author-unlabeled cells, in human and mouse?

Redraws from result tables already in this repo (no pipeline runs), for each organism in results/<organism>/:
  confidence_distribution/confidence_roc.tsv, confidence_distribution.tsv  (A: unlabeled vs labeled cells called unknown, pooled AUC)
  cutoff_tradeoff/cutoff_tradeoff.tsv                                     (B: labeled-cell subclass macro F1 by threshold)
  auc_vs_qc/auc_vs_qc.tsv, auc_vs_qc_correlation.tsv                      (C: per-study AUC vs UMI shift)
  unlabeled_fraction_vs_f1/unlabeled_fraction_vs_f1{,_correlation}.tsv    (D: per-sample F1 vs fraction author-unlabeled)
Mouse: census-map-fixes_with_unlabeled_test runs rescored under the split glutamatergic family. Human: the
human_unlabeled_ratio_native stage 1 run restricted to the paper's query studies (human_unlabeled_paper_studies).
Colours from benchmark-post-hoc/manuscript_palette.tsv; style and layout QA from benchmark-post-hoc/figstyle.py.
Writes to results/manuscript_figure/: fig_unlabeled_cutoff.png, layout_qa.json, note_numbers.tsv (every number the
supplementary note quotes) and manifest.json.
"""
import argparse, datetime, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd

BPH = "/space/grp/rschwartz/rschwartz/benchmark-post-hoc"
sys.path.insert(0, BPH)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=f"{ROOT}/results/manuscript_figure")
args = ap.parse_args()
os.makedirs(args.outdir, exist_ok=True)

ORGS = {"mus_musculus": "Mouse", "homo_sapiens": "Human"}
LS = {"mus_musculus": "-", "homo_sapiens": "--"}
SHAPE = {"mus_musculus": "o", "homo_sapiens": "D"}
FILES = {"roc": "confidence_distribution/confidence_roc.tsv", "conf": "confidence_distribution/confidence_distribution.tsv",
         "trade": "cutoff_tradeoff/cutoff_tradeoff.tsv", "qc": "auc_vs_qc/auc_vs_qc.tsv", "corr": "auc_vs_qc/auc_vs_qc_correlation.tsv",
         "frac": "unlabeled_fraction_vs_f1/unlabeled_fraction_vs_f1.tsv", "fcorr": "unlabeled_fraction_vs_f1/unlabeled_fraction_vs_f1_correlation.tsv"}
INPUTS = {f"{o}/{k}": f"{ROOT}/results/{o}/{v}" for o in ORGS for k, v in FILES.items()}
INPUTS["palette"], INPUTS["figstyle"] = fs.PALETTE_TSV, f"{BPH}/figstyle.py"
D = {o: {k: pd.read_csv(INPUTS[f"{o}/{k}"], sep="\t") for k in FILES} for o in ORGS}

METHODS = ["scvi_rf", "scvi_knn", "seurat"]
COL, NAME = fs.METHOD_COLORS, fs.METHOD_NAMES
MARKS = {0.25: "o", 0.5: "s", 0.75: "^"}
TMAX = 0.75  # the benchmark's threshold range

# A reads per-cell confidence, B the cutoff 0 run re-scored at each cutoff. Their unknown fractions should agree.
agree = {}
for o in ORGS:
    roc, trade = D[o]["roc"], D[o]["trade"]
    for m in METHODS:
        for c in MARKS:
            a = roc[(roc.method == m) & np.isclose(roc.cutoff, c)].iloc[0]
            b = trade[(trade.method == m) & np.isclose(trade.cutoff, c)].iloc[0]
            agree[f"{o}/{m}/{c}"] = max(abs(a.frac_labeled_unknown - b.frac_labeled_unknown), abs(a.frac_unlabeled_unknown - b.frac_unlabeled_unknown))
assert max(agree.values()) < 0.01, agree

fig = plt.figure(figsize=(fs.FULL_W, 150 * fs.MM))
gs = fig.add_gridspec(2, 2, left=0.11, right=0.98, bottom=0.085, top=0.80, wspace=0.42, hspace=0.62)
axA, axB, axC, axD = (fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2))

for o in ORGS:
    roc, trade, qc, frac, fcorr = (D[o][k] for k in ("roc", "trade", "qc", "frac", "fcorr"))
    for m in METHODS:
        r = roc[roc.method == m]
        axA.plot(r.frac_labeled_unknown, r.frac_unlabeled_unknown, color=COL[m], lw=1.6, ls=LS[o])
        d = trade[(trade.method == m) & (trade.cutoff <= TMAX + 1e-9)]
        axB.plot(d.cutoff, d.mean_macro_f1, color=COL[m], lw=1.6, ls=LS[o])
        for c, mk in MARKS.items():
            t = r[np.isclose(r.cutoff, c)].iloc[0]
            axA.scatter(t.frac_labeled_unknown, t.frac_unlabeled_unknown, marker=mk, s=26, color=COL[m], edgecolor="black", lw=0.5, zorder=3, clip_on=False)
            t = d[np.isclose(d.cutoff, c)].iloc[0]
            axB.scatter(t.cutoff, t.mean_macro_f1, marker=mk, s=26, color=COL[m], edgecolor="black", lw=0.5, zorder=3, clip_on=False)
        q = qc[qc.method == m]
        axC.scatter(q.umi_abs_log2, q.auc_unlabeled_lower, s=24, marker=SHAPE[o], color=COL[m], edgecolor="white", lw=0.5, zorder=3)
        f = frac[frac.method == m]
        axD.scatter(f.frac_unlabeled, f.mean_macro_f1, s=12, marker=SHAPE[o], color=COL[m], alpha=0.6, edgecolor="none", zorder=2)
        k = fcorr.set_index("method").loc[m]
        xs = np.array([f.frac_unlabeled.min(), f.frac_unlabeled.max()])
        axD.plot(xs, k.ols_intercept + k.ols_slope * xs, color=COL[m], lw=1.4, ls=LS[o], zorder=3)
    # one OLS line per classifier over both organisms' studies would mix organisms; C has one per organism and classifier
    for m in METHODS:
        q = qc[qc.method == m]
        if len(q) > 2:
            b1, b0 = np.polyfit(q.umi_abs_log2, q.auc_unlabeled_lower, 1)
            xs = np.array([0, q.umi_abs_log2.max()])
            axC.plot(xs, b0 + b1 * xs, color=COL[m], lw=1.1, ls=LS[o])

axA.plot([0, 1], [0, 1], ls=":", color="#888888", lw=1)
axA.set(xlim=(0, 1), ylim=(0, 1), xticks=[0, 0.5, 1], yticks=[0, 0.5, 1])
axA.set_xlabel("Labeled cells called unknown"); axA.set_ylabel("Unlabeled cells\ncalled unknown")
axB.set(xlim=(0, TMAX), ylim=(0.2, 1), xticks=[0, 0.25, 0.5, 0.75], yticks=[0.2, 0.6, 1])
axB.set_xlabel("Threshold"); axB.set_ylabel("Labeled-cell\nmacro F1")
axC.axhline(0.5, ls=":", color="#888888", lw=1)
axC.set(ylim=(0.45, 1), yticks=[0.5, 0.75, 1], xlim=(0, 3.7), xticks=[0, 1, 2, 3])
axC.set_xlabel("UMI shift, unlabeled vs. labeled (|log2|)"); axC.set_ylabel("AUC per study")
axD.set(xlim=(0, 1), ylim=(0, 1), xticks=[0, 0.5, 1], yticks=[0, 0.5, 1])
axD.set_xlabel("Fraction of sample unlabeled"); axD.set_ylabel("Labeled-cell macro F1\nper sample, threshold 0")

for ax, s in zip((axA, axB, axC, axD), "ABCD"):
    pos = ax.get_position(); W, H = fig.get_size_inches()
    fs.letter(fig, pos.x0 * W - 0.68, pos.y1 * H + 0.25, s)

auc = {o: D[o]["conf"][D[o]["conf"].study == "all"].set_index("method").auc_unlabeled_lower for o in ORGS}
h = [Line2D([], [], color=COL[m], lw=2, label=f"{NAME[m]} (AUC {auc['homo_sapiens'][m]:.2f} human, {auc['mus_musculus'][m]:.2f} mouse)") for m in METHODS]
h += [Line2D([], [], color="#555555", lw=1.6, ls=LS[o], marker=SHAPE[o], ms=5, label=ORGS[o]) for o in ("homo_sapiens", "mus_musculus")]
h += [Line2D([], [], marker=mk, ls="", color="#777777", markeredgecolor="black", markeredgewidth=0.5, ms=6, label=f"Threshold {c}") for c, mk in MARKS.items()]
fig.legend(handles=h[:3], loc="upper left", ncol=1, bbox_to_anchor=(0.0, 1.0), handletextpad=0.4, labelspacing=0.25)
fig.legend(handles=h[3:], loc="upper right", ncol=2, bbox_to_anchor=(1.0, 1.0), handletextpad=0.4, labelspacing=0.25, columnspacing=1.0)

png = f"{args.outdir}/fig_unlabeled_cutoff.png"
qa = fs.save(fig, png, qa_json=f"{args.outdir}/layout_qa.json")

# Every number the supplementary note quotes, from the same tables.
rows = []
for o in ORGS:
    conf, trade, corr, qc, frac, fcorr = (D[o][k] for k in ("conf", "trade", "corr", "qc", "frac", "fcorr"))
    for m in METHODS:
        rows.append((o, m, "pooled_auc", auc[o][m]))
        ps = conf[(conf.method == m) & (conf.study != "all")].auc_unlabeled_lower
        rows += [(o, m, "study_auc_min", ps.min()), (o, m, "study_auc_max", ps.max())]
        for c in (0.0, 0.25, 0.5, 0.75):
            t = trade[(trade.method == m) & np.isclose(trade.cutoff, c)].iloc[0]
            rows += [(o, m, f"macro_f1_t{c}", t.mean_macro_f1), (o, m, f"frac_labeled_unknown_t{c}", t.frac_labeled_unknown),
                     (o, m, f"frac_unlabeled_unknown_t{c}", t.frac_unlabeled_unknown)]
        for q in ("umi_abs_log2", "genes_abs_log2", "mito_abs_diff"):
            k = corr[(corr.method == m) & (corr.qc_measure == q)].iloc[0]
            rows += [(o, m, f"pearson_r_{q}", k.pearson_r), (o, m, f"pearson_p_{q}", k.pearson_p_value),
                     (o, m, f"spearman_rho_{q}", k.spearman_rho), (o, m, f"spearman_p_{q}", k.p_value)]
        k = fcorr.set_index("method").loc[m]
        rows += [(o, m, "frac_f1_spearman_rho", k.spearman_rho), (o, m, "frac_f1_spearman_p", k.p_value),
                 (o, m, "frac_f1_n_samples", k.n_samples), (o, m, "frac_f1_ols_slope", k.ols_slope)]
    t0 = trade[np.isclose(trade.cutoff, 0)]
    s = frac.drop_duplicates("query")
    rows += [(o, "all", "n_queries", int(t0.queries.iloc[0])), (o, "all", "n_labeled_cells", int(t0.n_labeled.iloc[0])),
             (o, "all", "n_unlabeled_cells", int(t0.n_unlabeled.iloc[0])), (o, "all", "n_studies_with_unlabeled", int(qc.study.nunique())),
             (o, "all", "n_samples", len(s)), (o, "all", "frac_unlabeled_min", s.frac_unlabeled.min()), (o, "all", "frac_unlabeled_max", s.frac_unlabeled.max())]
pd.DataFrame(rows, columns=["organism", "method", "quantity", "value"]).to_csv(f"{args.outdir}/note_numbers.tsv", sep="\t", index=False)


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
up = {o: json.load(open(f"{ROOT}/results/{o}/cutoff_tradeoff/manifest.json"))["data_version"] for o in ORGS}
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {o: {"upstream_rebuilt_dir": up[o]["rebuilt_dir"], "upstream_eval_commit": up[o]["eval_commit"]} for o in ORGS}
                           | {"taxonomy": "annotation-benchmark main (split mouse glutamatergic family)"},
           "roc_vs_tradeoff_max_absdiff": max(agree.values()),
           "inputs": {p: sha(p) for p in INPUTS.values()}, "output_sha256": sha(png), "layout_qa": qa},
          open(f"{args.outdir}/manifest.json", "w"), indent=1)
print(json.dumps(qa))
