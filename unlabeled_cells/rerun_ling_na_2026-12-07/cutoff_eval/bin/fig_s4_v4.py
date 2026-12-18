#!/usr/bin/env python
"""sc-manuscript Figure S4, draft v4: v3 (bin/fig_s4_v3.py, unchanged) plus panel E, classifier confidence against cell QC.

Run (manuscript figure): PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/fig_s4_v4.py --mad_full
Panel E reads ../confidence_qc/results/<organism>/confidence_qc/rho_by_study.tsv (confidence_qc/bin/confidence_qc.py):
per-study median over samples of the Spearman rho between top-class probability and the per-sample MAD distances of
Note 5: counts (d_umi, two-sided), genes (d_genes, two-sided), % mito (d_mito, upper side only), the pipeline's
genes-vs-counts residual (d_resid) and combined (d_combined; with --rho_root .../results_unscaled_2026-12-17 the plain
largest of the four, unscaled, Rachel 2026-12-17; the default rho_by_study holds the 2026-12-09 cutoff-normalized max), scope "all", for the labeled cells of
the Note 5 runs (variant labeled_unlabeled_run) and for the same samples with their author-unlabeled cells
(with_unlabeled); the same 3 human and 7 mouse studies as the other panels. One row per species, one column per metric;
drawn as D: per classifier (x groups, labelled under the bottom row), a white box for labeled cells only and a grey box
for with-unlabeled, each over the studies' median rho (same box style as D), with one dot per study in D's study colour
(dot area from the study's cells in that set, D's scale). No joining lines.
Unscaled combined filter (Rachel, 2026-12-17; manuscript run): --mad_dir mad_sweep_full_pre_normmax_2026-12-09 reads the
sweep kept before the 2026-12-09 normalisation, where combined is the plain largest of the four distances with one common
k (flag d_combined > k), and --rho_root confidence_qc/results_unscaled_2026-12-17 the matching panel E rho. k = 5 on that
curve is not the pipeline mask (mito default 20), so B draws no default circle on the combined curve; instead a zoom
inset near the origin marks the pipeline's default mask (UMI, genes, residual 5 MADs, mito 20, plus Scrublet doublets; the
OR of the flags, column pipeline_mask of <mad_dir>/cell_distances.tsv.gz) as a white diamond (human) or circle (mouse), per
sample, median over samples within study, then median over studies (every Figure S4 study, Ling-2024 included); one legend
entry, no label in the panel (2026-12-17 layout fix: the two species' points overlapped at full scale).
Ling-2024 (no chrM genes) is left out of the mito curve only; its combined distance is the max of UMI, genes and residual,
as in panel E, so B and E use the same studies (Rachel, 2026-12-17).
Proposed mask (Rachel, 2026-12-18): --mask_summary <qc_audit checks>/results/full_mask_summary.tsv (sc-manuscript
documents/qc_audit/data_driven_thresholds/checks/qc_cutoff_checks.py) moves the inset marker from the old 5/5/5/20 mask to
the proposed one (rows cutoffs "new", rule full_mask: the MAD flags at the per-species cutoffs plus Scrublet doublets;
aggregation sample_median, the same per sample, median within study, median over studies as above), and the per-metric
circles from the old defaults (5, and 20 for mito) to the proposed per-metric cutoffs k_umi, k_genes, k_resid, k_mito of
the same rows, read off each metric's sweep (median over studies). The legend calls them "Configuration cutoffs (B)" and
"Configuration mask, Hs / Mm (B, inset)" (Rachel via manuscript-server, 2026-12-18: no "proposed" or "nmads" on the figure).
Nine-study human configuration (Rachel, 2026-12-18): --human_summary <qc_audit>/all_human/results/full_mask_summary.tsv
(sc-manuscript documents/qc_audit/data_driven_thresholds/all_human) replaces the human rows of --mask_summary: rows
cutoff_set --human_cutoff_set (default all9_1pct, the cutoffs chosen on all nine human studies at a 1% labeled flag rate),
rule full_mask, eval_set --human_eval_set (default all9). Unlabeled cells exist only in the four Figure S4 studies, so the
unlabeled fraction is over those four; with eval_set all9 the labeled fraction is the median over all nine human studies
(eval_set S4 gives the four-study value). Mouse keeps the --mask_summary rows. The legend prints each species' cutoffs
(UMI/genes/residual/mito, read from the same rows).
No zoom inset (Rachel via manuscript-server, 2026-12-18): both species' mask markers sit on B's own axes.
Writes manifest_v4.json with data_version (copied from confidence_qc/results/manifest.json) besides the v3 fields.

v3 notes follow.
Every panel uses only studies with author-unlabeled cells (Ling-2024 is left out; bin/s4_restricted_curves.py).
Reads, per organism, from results/<organism>/:
  s4_restricted/roc.tsv, auc.tsv                                          (A: unlabeled vs labeled cells called unknown)
  manuscript_figure/auc_vs_delta_f1.tsv                                    (A with --mad: AUC printed = mean of per-study AUCs, cutoff 0)
  s4_restricted/f1_by_threshold.tsv                                       (B: labeled-cell subclass macro F1 by threshold, mean over queries)
  qc_distribution/qc_per_cell.tsv.gz                                      (C: per-cell UMI, genes, % mito; nuclei per study)
and results/manuscript_figure/optimal_threshold.tsv (Youden-optimal threshold per study; bin/optimal_threshold.py).
With --mad (the manuscript figure), a MAD QC panel becomes B (F1 becomes C, QC per cell D):
qc_mask_overlap/results/<organism>/mad_sweep/mad_sweep.tsv (bin/mad_sweep.py there): per-sample MAD QC on UMI,
genes, % mito (chrM genes by Ensembl ID) and their combination, nmads 1 to 5 in steps of 0.5; median over the Figure S4
studies of the fraction of unlabeled and of labeled cells flagged, on panel A's axes; circles at the pipeline defaults.
With --mad_full (implies --mad), B draws the full empirical curve instead: qc_mask_overlap/results/<organism>/mad_sweep_full/
mad_sweep_full.tsv and mad_auc.tsv (bin/mad_sweep.py --full_roc; adds the pipeline's genes-vs-counts residual, and
combined is the cutoff-normalized max of the four distances; at MAD cutoff k it flags cells with d_combined > k / 5, so
k = 5 and the circle are the pipeline's MAD mask at defaults), median over studies at each k of a dense grid from
-inf (every cell flagged, (1, 1)) to +inf (none flagged, (0, 0)); the combined mean-over-studies AUC sits in the lower
right (k values are not marked; their median points are printed to stdout). Panel A then also draws each curve's last step, from the last
threshold below 1 to cutoff 1 (every cell unknown, the point (1, 1)).
A: curve per classifier and organism, squares at threshold 0.5. B: macro F1 by threshold with each curve's pooled AUC printed
at its end; the dot marks the median across studies of the Youden-optimal threshold (F1 read off the curve; past the last
scored threshold, 0.95, the curve's last value) and the bar its range across studies (3 human, 7 mouse). C: QC per cell, boxes with each study weighted
equally (2,000 cells per study and group), dots at each study's median, dot area growing with the square root of the
study's nuclei in that group.
Writes the PNG, layout_qa_v3.json and manifest_v3.json (input sha256s, git commit) to --outdir.
"""
import argparse, datetime, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd

_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # <rerun>/cutoff_eval
# figstyle.py: benchmark-post-hoc root (this copy sits at benchmark-post-hoc/unlabeled_cells/<rerun>/cutoff_eval/bin);
# BPH overrides it, e.g. when run from the old unlabeled-cells location.
BPH = os.environ.get("BPH", os.path.abspath(os.path.join(_CODE, "..", "..", "..")))
sys.path.insert(0, BPH)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402

# Result tables: beside the code unless S4_DATA_DIR names the rerun directory that holds them.
RERUN = os.environ.get("S4_DATA_DIR", os.path.dirname(_CODE))
ROOT = os.path.join(RERUN, "cutoff_eval")
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=f"{ROOT}/results/manuscript_figure")
ap.add_argument("--png", default=f"{ROOT}/results/manuscript_figure/unlabeled_cutoff_v4.png")
ap.add_argument("--mad", action="store_true", help="add panel D (MAD QC sweep) next to A")
ap.add_argument("--mad_full", action="store_true", help="with --mad: full empirical MAD curves in B (mad_sweep_full)")
ap.add_argument("--mad_dir", default="mad_sweep_full", help="with --mad_full: folder under qc_mask_overlap/results/<organism>")
ap.add_argument("--rho_root", default=None, help="results folder holding <organism>/confidence_qc/rho_by_study.tsv and manifest.json")
ap.add_argument("--mask_summary", default=None, help="full_mask_summary.tsv: proposed mask (inset) and per-metric cutoffs (circles)")
ap.add_argument("--human_summary", default=None, help="all_human full_mask_summary.tsv: nine-study human configuration (replaces human rows)")
ap.add_argument("--human_cutoff_set", default="all9_1pct", help="cutoff_set row key in --human_summary")
ap.add_argument("--human_eval_set", default="all9", help="eval_set row key in --human_summary (all9 or S4)")
ap.add_argument("--tag", default="v4", help="suffix of layout_qa_<tag>.json and manifest_<tag>.json")
a = ap.parse_args()
a.mad = a.mad or a.mad_full

ORGS = {"homo_sapiens": "Human", "mus_musculus": "Mouse"}
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
COL, NAME = fs.METHOD_COLORS, fs.METHOD_NAMES
INPUTS = {}
for o in ORGS:
    for k, v in {"roc": "s4_restricted/roc.tsv", "conf": "s4_restricted/auc.tsv", "trade": "s4_restricted/f1_by_threshold.tsv",
                 "qc": "qc_distribution/qc_per_cell.tsv.gz"}.items():
        INPUTS[f"{o}/{k}"] = f"{ROOT}/results/{o}/{v}"
INPUTS["opt"] = f"{ROOT}/results/manuscript_figure/optimal_threshold.tsv"
INPUTS["auc_study"] = f"{ROOT}/results/manuscript_figure/auc_vs_delta_f1.tsv"  # per-study AUC (cutoff 0 rows)
MAD_ROOT = f"{RERUN}/qc_mask_overlap/results"
if a.mad:
    for o in ORGS:
        sub, tsv = (a.mad_dir, "mad_sweep_full.tsv") if a.mad_full else ("mad_sweep", "mad_sweep.tsv")
        INPUTS[f"{o}/mad"] = f"{MAD_ROOT}/{o}/{sub}/{tsv}"
        INPUTS[f"{o}/mad_auc"] = f"{MAD_ROOT}/{o}/{sub}/mad_auc.tsv"
        if a.mad_full:
            INPUTS[f"{o}/mad_cells"] = f"{MAD_ROOT}/{o}/{sub}/cell_distances.tsv.gz"
PM_MARK = {"homo_sapiens": "D", "mus_musculus": "o"}  # species markers, as in C
# B marker areas (pt^2), halved from 70 and 30 (Rachel, 2026-12-18); legend markers use ms = sqrt(area) to match
S_MASK, S_METRIC = 35, 15
UNSCALED = a.mad_full and "pre_normmax" in a.mad_dir  # combined = plain max, one common k: k = 5 is not the pipeline mask
# proposed mask (2026-12-18): per organism, the mask's flagged fractions and per-metric cutoffs, read from disk
PROP = None
if a.mask_summary:
    assert UNSCALED, "--mask_summary needs the unscaled sweep (inset)"
    _ms = pd.read_csv(a.mask_summary, sep="\t").query("cutoffs == 'new' and rule == 'full_mask' and aggregation == 'sample_median'")
    PROP = {}
    for o in ORGS:
        r_ = _ms[_ms.organism == o].set_index("group")
        assert len(r_) == 2 and r_.n_studies.nunique() == 1, o
        PROP[o] = dict(frac=(r_.loc["labeled", "pct_median_over_studies"] / 100, r_.loc["unlabeled", "pct_median_over_studies"] / 100),
                       n=int(r_.n_studies.iloc[0]), k={mt: float(r_[f"k_{mt}"].iloc[0]) for mt in ("umi", "genes", "resid", "mito")})
if a.human_summary:  # nine-study human configuration (2026-12-18): unlabeled over the S4 studies, labeled over eval_set
    assert PROP, "--human_summary needs --mask_summary (mouse rows)"
    _hs = pd.read_csv(a.human_summary, sep="\t").query("cutoff_set == @a.human_cutoff_set and rule == 'full_mask' and eval_set == @a.human_eval_set")
    r_ = _hs.set_index("group")
    assert len(r_) == 2, r_
    PROP["homo_sapiens"] = dict(frac=(r_.loc["labeled", "pct_median_over_studies"] / 100, r_.loc["unlabeled", "pct_median_over_studies"] / 100),
                                n=int(r_.loc["unlabeled", "n_studies"]), n_lab=int(r_.loc["labeled", "n_studies"]),
                                k={mt: float(r_[f"k_{mt}"].iloc[0]) for mt in ("umi", "genes", "resid", "mito")},
                                rows=f"cutoff_set {a.human_cutoff_set}, rule full_mask, eval_set {a.human_eval_set}")
    print("human configuration rows:", PROP["homo_sapiens"])
CQ_ROOT = a.rho_root or f"{RERUN}/confidence_qc/results"
for o in ORGS:
    INPUTS[f"{o}/rho"] = f"{CQ_ROOT}/{o}/confidence_qc/rho_by_study.tsv"
INPUTS["cq_manifest"] = f"{CQ_ROOT}/manifest.json"
if a.mask_summary:
    INPUTS["mask_summary"] = a.mask_summary
if a.human_summary:
    INPUTS["human_summary"] = a.human_summary
INPUTS["palette"], INPUTS["figstyle"] = fs.PALETTE_TSV, f"{BPH}/figstyle.py"
R = lambda k, **kw: pd.read_csv(INPUTS[k], sep="\t", **kw)
D = {o: {k: R(f"{o}/{k}") for k in ("roc", "conf", "trade")} for o in ORGS}
for o in ORGS:
    D[o]["qc"] = R(f"{o}/qc", usecols=["study", "author_unlabeled", "total_counts", "n_genes", "pct_mito"])
opt = R("opt").groupby(["organism", "method"]).optimal_threshold.agg(["min", "median", "max"])  # across studies (3 human, 7 mouse)
ABBR = {"homo_sapiens": "Hs", "mus_musculus": "Mm"}
# AUC printed in panel A: mean of per-study AUCs (each study weighted equally), not the pooled-cell AUC
_as = R("auc_study").query("cutoff == 0")
AUC_STUDY = {o: _as[_as.organism == o].groupby("method").auc_unlabeled_lower.mean() for o in ORGS}
# panel letters in reading order: with --mad the MAD sweep sits next to the threshold curves as B
L = dict(roc="A", mad="B", f1="C", qc="D") if a.mad else dict(roc="A", f1="B", qc="C")

# Layout in mm from the top: (top, bottom) of each row
ROWS = [(44, 106), (130, 170)] if a.mad_full else [(36, 98), (122, 162)] if a.mad else [(30, 92), (116, 156)]
E_TOP = ROWS[-1][1] + 19  # panel E: two rows (human, mouse) of 4 metric axes below D
E_ROWS = [(E_TOP, E_TOP + 25), (E_TOP + 30, E_TOP + 55)]
FH = E_ROWS[-1][1] + 54  # room for E's vertical classifier labels
fig = plt.figure(figsize=(fs.FULL_W, FH * fs.MM))
W, H = fig.get_size_inches()


def row(i, n, left, right, wspace, **kw):
    t, b = ROWS[i]
    return fig.add_gridspec(1, n, left=left, right=right, top=1 - t / FH, bottom=1 - b / FH, wspace=wspace, **kw)


def letter(ax, s, x_mm=1):
    fs.letter(fig, x_mm * fs.MM, ax.get_position().y1 * H + 0.2, s)


LS = {"homo_sapiens": "--", "mus_musculus": "-"}
gA = row(0, 3, 0.11, 0.97, 0.62, width_ratios=[1, 1, 1.2]) if a.mad else row(0, 2, 0.11, 0.87, 0.34, width_ratios=[1, 1.75])
# A: caught vs lost as the threshold increases, square at 0.5
ax = fig.add_subplot(gA[0, 0])
ends = []  # (end y, end x, label, colour): AUC (mean over studies with --mad) as a direct label at the end of each curve
for o in ORGS:
    auc = AUC_STUDY[o] if a.mad else D[o]["conf"].set_index("method").auc_unlabeled_lower
    for m in METHODS:
        r = D[o]["roc"][D[o]["roc"].method == m]
        if a.mad:  # curves end at the last scored threshold below 1 (at 1 every cell is unknown, the point (1, 1))
            if a.mad_full:  # full curve: the last step, to (1, 1), included
                ax.plot(r.frac_labeled_unknown, r.frac_unlabeled_unknown, color=COL[m], lw=1.6, ls=LS[o])
            r = r[r.cutoff < 1]
        ax.plot(r.frac_labeled_unknown, r.frac_unlabeled_unknown, color=COL[m], lw=1.6, ls=LS[o])
        t = r[np.isclose(r.cutoff, 0.5)].iloc[0]
        ax.scatter(t.frac_labeled_unknown, t.frac_unlabeled_unknown, marker="s", s=30, color=COL[m], edgecolor="black", lw=0.5, zorder=3)
        e = r.sort_values("cutoff").iloc[-1]
        ends.append((e.frac_unlabeled_unknown, e.frac_labeled_unknown, f"{ABBR[o]} {auc[m]:.2f}", COL[m]))
ax.plot([0, 1], [0, 1], ls=":", color="#888888", lw=1)


def auc_labels(ax, ends, step=0.075, dx=0.03):
    """Pooled AUC as a direct label beside each curve's end: to the right of ends left of x = 0.7, below and to the
    left of ends further right; labels pushed down so none overlap, with a dotted leader when a label moved."""
    y_prev = np.inf
    for y0, x0, txt, c in sorted(ends, reverse=True):
        right = x0 < 0.7
        y = min(y0 if right else y0 - 0.12, y_prev - step)
        y_prev = y
        xl = x0 + dx if right else x0 - dx
        if abs(y - y0) > 0.02:
            ax.plot([x0, xl], [y0, y], color=c, lw=0.7, ls=":", zorder=2)
        ax.text(xl, y, txt, color=c, fontsize=fs.TXT, fontweight="bold", va="center", ha="left" if right else "right", zorder=5,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.4))


if a.mad:
    auc_labels(ax, ends)
    ax.text(0.98, 0.04, "mean AUC\nover studies", fontsize=fs.TXT, ha="right", va="bottom")
ax.set(xlim=(0, 1), ylim=(0, 1), xticks=[0, 0.5, 1], yticks=[0, 0.5, 1])
ax.set_xlabel("Labeled cells\ncalled unknown"); ax.set_ylabel("Unlabeled cells\ncalled unknown"); letter(ax, L["roc"])

# MAD QC sweep (panel B with --mad) on A's axes. Median over studies (Figure S4 set) at each nmads; circle at the pipeline defaults.
# Metric colours: Okabe-Ito colours that manuscript_palette.tsv does not assign to classifiers (no QC-metric level there yet)
MCOL = {"umi": "#56B4E9", "genes": "#CC79A7", "mito": "#D55E00", "resid": "#8C564B", "combined": "#000000"}
MNAME = {"umi": "UMI", "genes": "Genes", "mito": "% mito", "resid": "Residual", "combined": "Combined"}
if a.mad:
    axD = fig.add_subplot(gA[0, 1])
    mad_ends = []
    NOMITO = {}  # organism -> Figure S4 studies without chrM genes (excluded from the mito curve only)
    MAD_K = {}  # median (FPR, TPR) of the combined curve at k = 1 to 5 (with --mad_full), printed below
    for o in ORGS:
        t = R(f"{o}/mad")
        t = t[t.in_fig_s4 & (t.study != "pooled_fig_s4")]
        # Ling-2024 rule (Rachel, 2026-12-17; replaces the 2026-12-08 rule): a study with no mito rows (no chrM genes) is
        # left out of the mito curve only. Its combined distance is the max of the distances it has (UMI, genes, residual),
        # as in panel E, so B and E use the same studies (caption note).
        NOMITO[o] = sorted(set(t.study) - set(t.loc[(t.metric == "mito") & t.tpr_unlabeled_flagged.notna(), "study"]))
        if NOMITO[o]:
            print(o, "excluded from mito MAD only; combined without mito (no chrM genes):", NOMITO[o])
        tc = t[~t.study.isin(NOMITO[o])]
        for mt in MCOL:
            tm = tc if mt == "mito" else t
            sw = tm[(tm.metric == mt) & (tm.nmads != "default")].assign(k=lambda x: x.nmads.astype(float))
            if sw.empty:  # residual only in mad_sweep_full
                continue
            med = sw.groupby("k")[["fpr_labeled_flagged", "tpr_unlabeled_flagged"]].median().sort_index()
            axD.plot(med.fpr_labeled_flagged, med.tpr_unlabeled_flagged, color=MCOL[mt], lw=1.6, ls=LS[o])
            if a.mad_full and mt == "combined":  # median points at k = 1 to 5, printed only (not drawn)
                MAD_K[o] = med.loc[[1.0, 2.0, 3.0, 4.0, 5.0]]
            if UNSCALED and mt == "combined":
                continue  # the default mask is drawn as its own point below
            if PROP:  # proposed per-metric cutoff: that k's row of each study, median over studies (as the curve)
                dft = med.loc[[kk for kk in med.index if np.isclose(kk, PROP[o]["k"][mt])]].iloc[0]
            else:
                dft = tm[(tm.metric == mt) & (tm.nmads == "default")][["fpr_labeled_flagged", "tpr_unlabeled_flagged"]].median()
            axD.scatter(dft.fpr_labeled_flagged, dft.tpr_unlabeled_flagged, marker="o", s=S_METRIC, color=MCOL[mt], edgecolor="black", lw=0.5, zorder=3)
        cm = t[(t.metric == "combined") & (t.nmads != "default")].assign(k=lambda x: x.nmads.astype(float))
        cm = cm.groupby("k")[["fpr_labeled_flagged", "tpr_unlabeled_flagged"]].median().sort_index().iloc[0]  # nmads 1: curve end
        # mean of per-study AUCs over the Figure S4 studies (each study weighted equally), not the pooled-cell AUC
        pa = R(f"{o}/mad_auc").query("in_fig_s4 and study != 'pooled_fig_s4' and metric == 'combined'").auc_unlabeled_higher.mean()
        mad_ends.append((cm.tpr_unlabeled_flagged, cm.fpr_labeled_flagged, f"{ABBR[o]} {pa:.2f}", MCOL["combined"]))
    if UNSCALED:  # pipeline default mask (MAD 5/5/20/5 + Scrublet, OR): per sample, median within study, median over studies
        PMASK = {}
        for o in ORGS:
            if PROP:  # proposed mask from the QC-audit summary; same studies as B
                st = set(R(f"{o}/mad").query("in_fig_s4 and study != 'pooled_fig_s4'").study)
                assert PROP[o]["n"] == len(st), (o, PROP[o]["n"], len(st))
                PMASK[o] = (*PROP[o]["frac"], PROP[o]["n"])
                print(o, f"proposed mask {PROP[o]['k']}, per-sample median: labeled {100 * PMASK[o][0]:.3f}%, "
                         f"unlabeled {100 * PMASK[o][1]:.3f}% ({PROP[o]['n']} studies)")
                continue
            cdm = R(f"{o}/mad_cells", usecols=["study", "sample_id", "unlabeled", "pipeline_mask"], dtype={"sample_id": str})
            st = set(R(f"{o}/mad").query("in_fig_s4 and study != 'pooled_fig_s4'").study)
            cdm = cdm[cdm.study.isin(st)]
            cdm["unl"] = cdm.unlabeled.astype(str) == "True"
            cdm["pm"] = cdm.pipeline_mask.astype(str) == "True"
            ps = cdm.groupby(["study", "sample_id", "unl"]).pm.mean().groupby(["study", "unl"]).median().groupby("unl").median()
            PMASK[o] = (ps[False], ps[True], cdm.study.nunique())
            print(o, f"pipeline mask, per-sample median: labeled {100 * ps[False]:.3f}%, unlabeled {100 * ps[True]:.3f}% "
                     f"({cdm.study.nunique()} studies)")
        # no zoom inset (Rachel via manuscript-server, 2026-12-18): the mask sits on B's own axes as a white diamond (human) or
        # white circle (mouse), larger than and unlike the filled per-metric circles
        for o in ORGS:
            axD.scatter(PMASK[o][0], PMASK[o][1], marker=PM_MARK[o], s=S_MASK, color="#FFFFFF", edgecolor="black", lw=1.3, zorder=6)
    axD.plot([0, 1], [0, 1], ls=":", color="#888888", lw=1)
    if not a.mad_full:
        auc_labels(axD, mad_ends)
        axD.text(0.98, 0.04, "mean AUC\nover studies", fontsize=fs.TXT, ha="right", va="bottom")
    else:  # the k = 1 point sits mid-curve on the full curve: AUCs go in the empty lower right instead
        axD.text(0.98, 0.04, "Combined AUC\n" + "\n".join(e[2] for e in mad_ends), fontsize=fs.TXT,
                 ha="right", va="bottom", linespacing=1.15)
    if a.mad_full:
        for o, kk in MAD_K.items():
            print(o, "combined curve, median over studies at k:", kk.round(4).to_dict("index"))
    axD.set(xlim=(0, 1), ylim=(0, 1), xticks=[0, 0.5, 1], yticks=[0, 0.5, 1])
    axD.set_xlabel("Labeled cells\nflagged by QC"); axD.set_ylabel("Unlabeled cells\nflagged by QC")
    letter(axD, L["mad"], axD.get_position().x0 * W / fs.MM - 22)

# B: labeled-cell macro F1 by threshold; AUC at each curve end; Youden optimum (median, min to max across studies)
ax = fig.add_subplot(gA[0, 2 if a.mad else 1])
ends = []
for o in ORGS:
    auc = D[o]["conf"].set_index("method").auc_unlabeled_lower
    for m in METHODS:
        d = D[o]["trade"][D[o]["trade"].method == m].sort_values("cutoff")
        ax.plot(d.cutoff, d.mean_macro_f1, color=COL[m], lw=1.6, ls=LS[o])
        lo, q50, hi = opt.loc[(o, m)]
        y = np.interp(q50, d.cutoff, d.mean_macro_f1)
        ax.plot([lo, hi], [y, y], color=COL[m], lw=4, alpha=0.55, solid_capstyle="butt", zorder=3)
        ax.scatter(q50, y, s=36, marker="D" if o == "homo_sapiens" else "o", color=COL[m], edgecolor="black", lw=0.8, zorder=4)
        ends.append([d.mean_macro_f1.iloc[-1], d.cutoff.iloc[-1], f"{ABBR[o]} {auc[m]:.2f}", m])
ends.sort()
ys = [e[0] for e in ends]
for i in range(1, len(ys)):  # keep the direct labels apart
    ys[i] = max(ys[i], ys[i - 1] + 0.085)
for (y0, x0, txt, m), y in zip(ends, ys) if not a.mad else []:  # with --mad the AUCs label panel A instead
    ax.plot([x0, 1.0, 1.03], [y0, y, y], color=COL[m], lw=0.7, ls=":", clip_on=False)  # leader from curve end to label
    ax.text(1.04, y, txt, color=COL[m], fontsize=fs.TXT, fontweight="bold", va="center", ha="left", transform=ax.get_yaxis_transform(), clip_on=False)
ax.set(xlim=(0, 1), ylim=(0.1, 1), xticks=[0, 0.5, 1], yticks=[0.2, 0.6, 1])
ax.set_xlabel("Threshold"); ax.set_ylabel("Labeled-cell\nmacro F1")
if not a.mad:
    ax.text(1.04, 1.04, "AUC", fontsize=fs.TXT, ha="left", va="bottom", transform=ax.transAxes)
letter(ax, L["f1"], ax.get_position().x0 * W / fs.MM - (20 if a.mad else 26))  # clear of the neighbouring panel's corner

GRP = {"labeled": ("#FFFFFF", "Labeled"), "author_unlabeled": ("#999999", "Unlabeled")}

# C: QC per cell, labeled vs unlabeled, each study weighted equally in the boxes; one dot per study at its median,
# dot area proportional to the square root of that study's nuclei in the group
QC_PER_STUDY = 2000
TOL = list(fs.PALETTE["study"].values())  # Paul Tol muted, manuscript_palette.tsv; numbered within each organism
SCOL = {o: {st: TOL[i] for i, st in enumerate(sorted(D[o]["qc"].study.unique()))} for o in ORGS}
NMAX = max(int(D[o]["qc"].groupby(["study", "author_unlabeled"]).size().max()) for o in ORGS)
dot_size = lambda n: 6 + 110 * np.sqrt(np.asarray(n) / NMAX)  # marker area grows with the square root of the nuclei count
gD = row(1, 3, 0.12, 0.97, 0.45)
for k, (col, lab, logy) in enumerate((("total_counts", "UMI per cell", True), ("n_genes", "Genes per cell", True), ("pct_mito", "% mitochondrial", False))):
    ax = fig.add_subplot(gD[0, k])
    pos, data, cols = [], [], []
    for i, o in enumerate(ORGS):
        q = pd.concat(x.sample(min(len(x), QC_PER_STUDY), random_state=0) for _, x in D[o]["qc"].groupby(["study", "author_unlabeled"]))
        for jj, grp in enumerate(GRP):
            v = q.loc[q.author_unlabeled == (grp == "author_unlabeled"), col].dropna().values
            data.append(v[v > 0] if logy else v); pos.append(i * 2.6 + jj); cols.append(GRP[grp][0])
    bp = ax.boxplot(data, positions=pos, widths=0.75, whis=(10, 90), showfliers=False, patch_artist=True,
                    medianprops={"color": "black", "lw": 1.4}, boxprops={"lw": 0.8}, whiskerprops={"lw": 0.8}, capprops={"lw": 0.8})
    for b, c in zip(bp["boxes"], cols):
        b.set_facecolor(c); b.set_alpha(0.9)
    for i, o in enumerate(ORGS):
        for jj, grp in enumerate(GRP):
            q = D[o]["qc"][D[o]["qc"].author_unlabeled == (grp == "author_unlabeled")]
            st = q.groupby("study")[col].agg(["median", "size"]).sort_index()
            xs = i * 2.6 + jj + np.linspace(-0.18, 0.18, len(st))
            ax.scatter(xs, st["median"], s=dot_size(st["size"]), c=[SCOL[o][x] for x in st.index], edgecolor="black", lw=0.5, zorder=4)
    if logy:
        ax.set_yscale("log")
    ax.set_xticks([0.5, 3.1]); ax.set_xticklabels(list(ORGS.values())); ax.set_xlim(-0.7, 4.3); ax.set_ylabel(lab)
    if k == 0:
        letter(ax, L["qc"])

# E: per-study Spearman rho of top-class probability with each MAD distance; one row per species, one column per distance.
# Per classifier, two boxes over studies: labeled cells only (classifier colour) and with author-unlabeled cells (hatched).
L["rho"] = "E"
VAR = {"labeled_unlabeled_run": "Labeled only", "with_unlabeled": "With unlabeled"}
EMET = {"d_umi": "Counts", "d_genes": "Genes", "d_mito": "% mito", "d_resid": "Residual", "d_combined": "Combined"}  # MAD distances (caption)
RHO = pd.concat(R(f"{o}/rho") for o in ORGS)
RHO = RHO[(RHO.scope == "all") & RHO.variant.isin(VAR) & RHO.metric.isin(EMET)]
for o in ORGS:  # same studies as the other panels
    assert set(RHO[RHO.organism == o].study) == set(D[o]["qc"].study), o
CQ_DV = json.load(open(INPUTS["cq_manifest"]))["data_version"]
gE = fig.add_gridspec(2, len(EMET), left=0.115, right=0.975, top=1 - E_ROWS[0][0] / FH, bottom=1 - E_ROWS[1][1] / FH, wspace=0.10, hspace=5 / 25)
axE = None
for i, o in enumerate(ORGS):
    for k, (mt, mlab) in enumerate(EMET.items()):
        ax = fig.add_subplot(gE[i, k], sharey=axE); axE = axE or ax
        ax.axhline(0, color="#888888", lw=0.8, ls=":", zorder=0)
        for j, m in enumerate(METHODS):
            r_ = RHO[(RHO.organism == o) & (RHO.method == m) & (RHO.metric == mt)]
            t = r_.pivot(index="study", columns="variant", values="median_rho").sort_index()
            n = r_.pivot(index="study", columns="variant", values="n_cells").sort_index()
            xs = [j * 3.0 + jj for jj in (0, 1)]
            bp = ax.boxplot([t[v].dropna().values for v in VAR], positions=xs, widths=0.75, whis=(10, 90), showfliers=False, patch_artist=True,
                            medianprops={"color": "black", "lw": 1.4}, boxprops={"lw": 0.8}, whiskerprops={"lw": 0.8}, capprops={"lw": 0.8})
            for b, c in zip(bp["boxes"], (GRP["labeled"][0], GRP["author_unlabeled"][0])):  # D's white / grey
                b.set_facecolor(c); b.set_alpha(0.9)
            for x, v in zip(xs, VAR):
                ax.scatter(x + np.linspace(-0.18, 0.18, len(t)), t[v].values, s=dot_size(n[v].values), c=[SCOL[o][st] for st in t.index],
                           edgecolor="black", lw=0.5, zorder=4)
        ax.set_xticks([j * 3.0 + 0.5 for j in range(len(METHODS))], [NAME[m] for m in METHODS] if i == len(ORGS) - 1 else [], rotation=90)  # vertical: horizontal labels collide at 5 columns
        ax.tick_params(axis="x", length=0); ax.set_xlim(-0.8, 7.8); ax.spines["bottom"].set_visible(False)
        ax.set_ylim(-0.75, 0.75); ax.set_yticks([-0.5, 0, 0.5])
        if i == 0:
            ax.set_title(mlab, fontsize=fs.TXT)
        if k == 0:
            ax.set_ylabel(f"{ORGS[o]}\nSpearman ρ")
        else:
            ax.tick_params(labelleft=False)
        if i == 0 and k == 0:
            letter(ax, L["rho"])

h = [Patch(facecolor=COL[m], edgecolor="none", label=NAME[m]) for m in METHODS]  # colour patches; line style is species only
h += [Line2D([], [], color="#555555", lw=1.6, ls=LS[o], marker="D" if o == "homo_sapiens" else "o", ms=5, label=ORGS[o]) for o in ORGS]
LU = [Patch(facecolor="#FFFFFF", edgecolor="black", lw=0.8, label="Labeled"),  # D and E (E: grey = with unlabeled cells added)
      Patch(facecolor="#999999", edgecolor="black", lw=0.8, label="Unlabeled")]  # left legend: room for the cutoff numbers on the right (2026-12-18)
h2 = [Line2D([], [], marker="s", ls="", color="#888888", markeredgecolor="black", ms=6, label=f"Threshold 0.5 ({L['roc']})"),
      Line2D([], [], color="#888888", lw=4, alpha=0.6, marker="o", markerfacecolor="#888888", markeredgecolor="black", ms=6,
             label="Optimal threshold across studies:\nmedian (dot), min to max (bar)"),
      *([Line2D([], [], marker="o", ls="", color="#888888", markeredgecolor="black", ms=np.sqrt(S_METRIC), label=(f"Configuration cutoffs ({L.get('mad')})"  # short label, cutoff values dropped (Rachel via manuscript-server, 2026-12-18)
          if PROP else f"Pipeline default nmads ({L.get('mad')})"))] if a.mad else []),
      *([(Line2D([], [], marker="D", ls="", markerfacecolor="#FFFFFF", markeredgecolor="black", ms=np.sqrt(S_MASK)),
          Line2D([], [], marker="o", ls="", markerfacecolor="#FFFFFF", markeredgecolor="black", ms=np.sqrt(S_MASK)))] if a.mad and UNSCALED else []),
      ]
h3 = [Line2D([], [], marker="o", ls="", color="#BBBBBB", markeredgecolor="black", markeredgewidth=0.5, ms=np.sqrt(float(dot_size(n))), label=f"{n // 1000:,}k")
      for n in (2000, 30000, 300000)]
if a.mad:  # QC metrics of D join the classifier legend
    h = h[:3] + [Patch(facecolor=MCOL[mt], edgecolor="none", label=MNAME[mt]) for mt in MCOL] + h[3:]  # QC colours appear only in B
h = h + LU
fig.legend(handles=h, loc="upper left", ncol=3 if a.mad else 2, bbox_to_anchor=(0.0, 1.0), handletextpad=0.4, labelspacing=0.25, columnspacing=1.0)
lab2 = [f"{'Configuration mask + Scrublet' if PROP else 'Pipeline mask'}, Hs / Mm ({L.get('mad')})" if isinstance(x, tuple) else x.get_label() for x in h2]  # one entry
fig.legend(handles=h2, labels=lab2, loc="upper right", ncol=1, bbox_to_anchor=(1.0, 1.0), handletextpad=0.4, labelspacing=0.25,
           handler_map={tuple: HandlerTuple(ndivide=None, pad=0.6)})
fig.legend(handles=h3, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.0), handletextpad=0.3, columnspacing=1.0,
           title=f"Dot area: nuclei in the group ({L['qc']}, {L['rho']})", frameon=False)
hs = [Line2D([], [], marker="o", ls="", markerfacecolor=c, markeredgecolor="black", markeredgewidth=0.5, ms=7, label=f"{ABBR[o]} {st}")
      for o in ORGS for st, c in SCOL[o].items()]
fig.legend(handles=hs, loc="lower center", ncol=4, bbox_to_anchor=(0.5, 13 / FH), handletextpad=0.2, columnspacing=0.8, labelspacing=0.3,
           title=f"Study median ({L['qc']}, {L['rho']})", frameon=False)

qa = fs.save(fig, a.png, qa_json=f"{a.outdir}/layout_qa_{a.tag}.json")


def sha(p):
    h_ = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h_.update(b)
    return h_.hexdigest()


git = lambda *x: subprocess.run(["git", "-C", ROOT, *x], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "data_version": {"confidence_qc (E)": CQ_DV, "confidence_qc_manifest_timestamp": json.load(open(INPUTS["cq_manifest"]))["timestamp"],
                            "other panels": "cutoff_eval and qc_mask_overlap results listed in inputs (sha256)"},
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "inputs": {p: sha(p) for p in INPUTS.values()}, "output": a.png, "output_sha256": sha(a.png), "layout_qa": qa},
          open(f"{a.outdir}/manifest_{a.tag}.json", "w"), indent=1)
print(json.dumps(qa))

