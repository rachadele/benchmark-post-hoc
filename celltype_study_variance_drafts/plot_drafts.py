#!/usr/bin/env python3
"""Three draft merges of manuscript Figure 3 and Figure S3 (per-cell-type F1 across studies
and parameter settings), human and mouse, subclass level.

Input: study_config_f1.tsv.gz from prep.py (mean subclass F1 over each study's samples for
every cell type x study x classifier x reference x reference size x threshold).
Row order and families: Figure S3's celltype_cutoff_heatmap_f1.tsv and the census maps, via
evaluation_summary.nf/bin/standalone/plot_celltype_cutoff_heatmap.py.

  option 1  variance decomposition per cell type (OLS main effects, type II sums of squares)
  option 2  per-study median F1 and 10-90% range over all configurations, production marked
  option 3  Figure S3 heatmap (mean over studies) plus between-study and between-setting SD

Outputs: sc-manuscript/assets/images/drafts/fig3_merge_option_{1,2,3}.png, and in this folder
variance_decomposition.tsv, study_spread.tsv, sd_summary.tsv, layout_qa.json, manifest.json.
Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python plot_drafts.py
"""
import datetime as dt
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ESN = "/space/grp/rschwartz/rschwartz/evaluation_summary.nf"
sys.path.insert(0, f"{ESN}/bin/standalone")
from plot_celltype_cutoff_heatmap import family_map, row_order, sha256, SHORT  # noqa: E402
sys.path.insert(0, os.path.dirname(HERE))
import figstyle as fs  # noqa: E402  (sets rcParams after the import above)

import matplotlib as mpl  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import statsmodels.formula.api as smf  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from statsmodels.stats.anova import anova_lm  # noqa: E402

IN = os.path.join(HERE, "study_config_f1.tsv.gz")
ORDER_TSV = f"{ESN}/combined_orgs/split_taxonomy/celltype_cutoff_heatmap_f1.tsv"
MAPS = {"Human": f"{ESN}/2024-07-01/homo_sapiens_three_classifier_cmc_only/census_map_human.HEAD_852f62e5.tsv",
        "Mouse": f"{ESN}/assets/census_map_mouse_author.tsv"}
OUTDIR = "/space/grp/rschwartz/rschwartz/sc-manuscript/assets/images/drafts"
PROD = dict(method="scvi_rf", reference="whole cortex", subsample_ref=500, cutoff=0.0)
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
FACTORS = ["study", "method", "reference", "subsample_ref", "cutoff"]
# Paul Tol "vibrant" (colour-blind safe); grey for the interaction residual.
COMP = {"study": ("Study", "#EE7733"), "method": ("Classifier", "#0077BB"),
        "reference": ("Reference", "#009988"), "subsample_ref": ("Reference size", "#EE3377"),
        "cutoff": ("Threshold", "#33BBEE"), "resid": ("Interactions", "#BBBBBB")}
ROW = 4.6  # mm per cell-type row


def setup():
    d = pd.read_csv(IN, sep="\t")
    pal = pd.read_csv(fs.PALETTE_TSV, sep="\t")
    fam_pal = pal[pal.level == "family"]
    fam_col = dict(zip(fam_pal.label, fam_pal.hex)) | {"Other": "#D9D9D9"}
    fam_order = list(fam_pal.label) + ["Other"]
    st_col = list(pal[pal.level == "study"].sort_values("label", key=lambda v: v.astype(int)).hex)
    order = pd.read_csv(ORDER_TSV, sep="\t")
    blocks = {}
    for org in ("Human", "Mouse"):
        x = d[d.organism == org].copy()
        x["family"] = x.label.map(family_map(MAPS[org])).fillna("Other")
        labs, fams = row_order(order[order.organism == org], fam_order)
        keep = [(l, f) for l, f in zip(labs, fams) if l in set(x.label)]
        missing = set(x.label) - set(labs)
        if missing:
            sys.exit(f"{org}: labels not in {ORDER_TSV}: {sorted(missing)}")
        studies = sorted(x.study.unique())
        blocks[org] = dict(d=x, labs=[k[0] for k in keep], fams=[k[1] for k in keep],
                           studies=studies, scol={s: st_col[i] for i, s in enumerate(studies)})
    return blocks, fam_col, fam_order


def text_mm(fig, s, size=fs.TXT):
    r = fig.canvas.get_renderer()
    t = fig.text(0, 0, s, fontsize=size)
    w = t.get_window_extent(r).width / fig.dpi * 25.4
    t.remove()
    return w


class Page:
    """Axes placed in mm from the top-left corner."""
    def __init__(self, W, H):
        self.W, self.H = W, H
        self.fig = plt.figure(figsize=(W * fs.MM, H * fs.MM))

    def ax(self, x, y, w, h, **kw):
        return self.fig.add_axes([x / self.W, 1 - (y + h) / self.H, w / self.W, h / self.H], **kw)

    def text(self, x, y, s, **kw):
        return self.fig.text(x / self.W, 1 - y / self.H, s, **kw)

    def letter(self, x, y, s):
        self.text(x, y, s, fontsize=fs.LET, fontweight="bold", va="top", ha="left")


def label_column(pg, b, x_right, y0, fam_col, strip_x):
    """Cell-type names (right-aligned at x_right) and family strip; rows from y0."""
    for i, (l, f) in enumerate(zip(b["labs"], b["fams"])):
        yc = y0 + (i + 0.5) * ROW
        pg.text(x_right, yc, SHORT.get(l, l), ha="right", va="center", fontsize=fs.TXT)
        a = pg.ax(strip_x, y0 + i * ROW, 2.5, ROW)
        a.add_patch(Rectangle((0, 0), 1, 1, color=fam_col[f], lw=0))
        a.set_axis_off()


def fam_breaks(b):
    return [i for i in range(1, len(b["fams"])) if b["fams"][i] != b["fams"][i - 1]]


def family_legend(pg, x, y, fams_used, fam_col, ncol=2, colw=40):
    pg.text(x, y, "Family", fontweight="bold", va="center", fontsize=fs.TXT)
    seen, ents = set(), []
    for f in fams_used:
        if fam_col[f] not in seen:
            seen.add(fam_col[f]); ents.append(f)
    nrow = -(-len(ents) // ncol)
    for k, f in enumerate(ents):
        cx, cy = x + (k // nrow) * colw, y + 4.6 * (1 + k % nrow)
        a = pg.ax(cx, cy - 1.6, 3.2, 3.2)
        a.add_patch(Rectangle((0, 0), 1, 1, color=fam_col[f], lw=0)); a.set_axis_off()
        pg.text(cx + 4.2, cy, SHORT.get(f, f), va="center", fontsize=fs.TXT)
    return y + 4.6 * (nrow + 1)


def study_legend(pg, x, y, org, b):
    pg.text(x, y, f"{org} study", fontweight="bold", va="center", fontsize=fs.TXT)
    for k, s in enumerate(b["studies"]):
        cy = y + 4.4 * (k + 1)
        a = pg.ax(x, cy - 1.6, 3.2, 3.2)
        a.scatter([0.5], [0.5], s=22, color=b["scol"][s], edgecolor="black", lw=0.4)
        a.set_xlim(0, 1); a.set_ylim(0, 1); a.set_axis_off()
        pg.text(x + 4.2, cy, s, va="center", fontsize=fs.TXT)
    return y + 4.4 * (len(b["studies"]) + 1)


def used_fams(blocks, fam_order):
    u = set(blocks["Human"]["fams"]) | set(blocks["Mouse"]["fams"])
    return [f for f in fam_order if f in u]


# ---------------------------------------------------------------- option 1
def decompose(blocks):
    rows = []
    for org, b in blocks.items():
        for l in b["labs"]:
            x = b["d"][b["d"].label == l].copy()
            n_st = x.study.nunique()
            terms = [f for f in FACTORS if x[f].nunique() > 1]
            sst = float(((x.f1 - x.f1.mean()) ** 2).sum())
            rec = dict(organism=org, label=l, n_studies=n_st, n_cells=len(x),
                       total_sd=float(x.f1.std()), estimable=n_st > 1)
            if n_st > 1 and sst > 0:
                m = smf.ols("f1 ~ " + " + ".join(f"C({t})" for t in terms), data=x).fit()
                aov = anova_lm(m, typ=2)
                for t in FACTORS:
                    rec[t] = float(aov.loc[f"C({t})", "sum_sq"]) / sst if t in terms else 0.0
                rec["resid"] = float(aov.loc["Residual", "sum_sq"]) / sst
                rec["unassigned"] = 1 - sum(rec[k] for k in FACTORS + ["resid"])
            rows.append(rec)
    return pd.DataFrame(rows)


def option1(blocks, fam_col, fam_order, dec):
    W, BW = 183, 44
    probe = plt.figure()
    lw = {o: max(text_mm(probe, SHORT.get(l, l)) for l in b["labs"]) + 1 for o, b in blocks.items()}
    plt.close(probe)
    TOP = 14
    nh, nm = len(blocks["Human"]["labs"]), len(blocks["Mouse"]["labs"])
    H = TOP + max(nh * ROW + 16, nm * ROW + 16 + 72)
    pg = Page(W, H)
    x0, axes = 1, []
    for org, b in blocks.items():
        xl = x0 + lw[org]
        label_column(pg, b, xl, TOP, fam_col, xl + 0.8)
        ax = pg.ax(xl + 4.5, TOP, BW, len(b["labs"]) * ROW)
        axes.append(ax)
        dd = dec[dec.organism == org].set_index("label")
        for i, l in enumerate(b["labs"]):
            r = dd.loc[l]
            if not r.estimable:
                ax.text(0.02, i, "1 study", va="center", fontsize=fs.TXT, color="#555555")
                continue
            left = 0.0
            for k in FACTORS + ["resid"]:
                v = max(r[k], 0)
                ax.barh(i, v, left=left, height=0.8, color=COMP[k][1], lw=0)
                left += v
        for i, l in enumerate(b["labs"]):
            ax.text(1.03, i, f"{dd.loc[l].total_sd:.2f}", va="center", fontsize=fs.TXT,
                    transform=ax.get_yaxis_transform())
        ax.text(1.03, -1.0, "SD", va="center", fontsize=fs.TXT, fontweight="bold",
                transform=ax.get_yaxis_transform())
        for k in fam_breaks(b):
            ax.axhline(k - 0.5, color="white", lw=1.2)
        ax.set_ylim(len(b["labs"]) - 0.5, -0.5)
        ax.set_xlim(0, 1)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["0", "0.5", "1"])
        ax.set_xlabel("Share of F1 variance")
        pg.text(xl + 4.5 + BW / 2, 5, f"{org}, {len(b['studies'])} studies", ha="center",
                va="center", fontweight="bold", fontsize=fs.AX)
        pg.letter(max(x0 - 1, 0), 2, "A" if org == "Human" else "B")
        x0 = xl + 4.5 + BW + 12
    # legends below the mouse block
    xm = 1 + lw["Human"] + 4.5 + BW + 12 + 2
    y = TOP + nm * ROW + 18
    pg.text(xm, y, "Source of variance", fontweight="bold", va="center", fontsize=fs.TXT)
    keys = FACTORS + ["resid"]
    for k, key in enumerate(keys):
        cx, cy = xm + (k // 3) * 36, y + 4.6 * (1 + k % 3)
        a = pg.ax(cx, cy - 1.6, 3.2, 3.2)
        a.add_patch(Rectangle((0, 0), 1, 1, color=COMP[key][1], lw=0)); a.set_axis_off()
        pg.text(cx + 4.2, cy, COMP[key][0], va="center", fontsize=fs.TXT)
    family_legend(pg, xm, y + 22, used_fams(blocks, fam_order), fam_col, colw=41)
    return pg.fig, axes


# ---------------------------------------------------------------- option 2
def spread(blocks):
    rows = []
    for org, b in blocks.items():
        d = b["d"]
        prod = d[(d.method == PROD["method"]) & (d.reference == PROD["reference"])
                 & (d.subsample_ref == PROD["subsample_ref"]) & (d.cutoff == PROD["cutoff"])]
        pr = prod.set_index(["label", "study"]).f1
        g = d.groupby(["label", "study"]).f1
        s = pd.DataFrame({"median": g.median(), "q10": g.quantile(0.1), "q90": g.quantile(0.9),
                          "n_configs": g.size()}).reset_index()
        s["production"] = [pr.get((l, st), np.nan) for l, st in zip(s.label, s.study)]
        s.insert(0, "organism", org)
        rows.append(s)
    return pd.concat(rows)


def option2(blocks, fam_col, fam_order, sp):
    W, PW, R2 = 183, 46, 6.0
    probe = plt.figure()
    lw = {o: max(text_mm(probe, SHORT.get(l, l)) for l in b["labs"]) + 1 for o, b in blocks.items()}
    plt.close(probe)
    TOP = 14
    nh, nm = len(blocks["Human"]["labs"]), len(blocks["Mouse"]["labs"])
    H = TOP + max(nh * R2 + 16, nm * R2 + 16 + 112)
    pg = Page(W, H)
    global ROW
    old, ROW = ROW, R2
    x0, axes = 1, []
    for org, b in blocks.items():
        xl = x0 + lw[org]
        label_column(pg, b, xl, TOP, fam_col, xl + 0.8)
        ax = pg.ax(xl + 4.5, TOP, PW, len(b["labs"]) * ROW)
        axes.append(ax)
        s = sp[sp.organism == org]
        for i, l in enumerate(b["labs"]):
            r = s[s.label == l].sort_values("study")
            n = len(r)
            offs = np.linspace(-0.34, 0.34, n) if n > 1 else np.array([0.0])
            for o, (_, q) in zip(offs, r.iterrows()):
                c = b["scol"][q.study]
                ax.plot([q.q10, q.q90], [i + o] * 2, color=c, lw=1.1, solid_capstyle="butt", zorder=2)
                ax.scatter(q["median"], i + o, s=9, color=c, edgecolor="black", lw=0.3, zorder=3)
                if not np.isnan(q.production):
                    ax.scatter(q.production, i + o, marker="|", s=16, color="black", lw=0.9, zorder=4)
        for k in fam_breaks(b):
            ax.axhline(k - 0.5, color="#BBBBBB", lw=0.6)
        for v in (0.25, 0.5, 0.75):
            ax.axvline(v, color="#EEEEEE", lw=0.6, zorder=0)
        ax.set_ylim(len(b["labs"]) - 0.5, -0.5)
        ax.set_xlim(-0.02, 1.02); ax.set_yticks([]); ax.spines["left"].set_visible(False)
        ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["0", "0.5", "1"])
        ax.set_xlabel("Mean F1 per study")
        pg.text(xl + 4.5 + PW / 2, 5, f"{org}, {len(b['studies'])} studies", ha="center",
                va="center", fontweight="bold", fontsize=fs.AX)
        pg.letter(max(x0 - 1, 0), 2, "A" if org == "Human" else "B")
        x0 = xl + 4.5 + PW + 10
    ROW = old
    xm = 1 + lw["Human"] + 4.5 + PW + 10 + 2
    y = TOP + nm * R2 + 18
    # key for the marks
    pg.text(xm, y, "Each study", fontweight="bold", va="center", fontsize=fs.TXT)
    a = pg.ax(xm, y + 2.6, 9, 3.6); a.set_axis_off(); a.set_xlim(0, 1); a.set_ylim(0, 1)
    a.plot([0.05, 0.95], [0.5, 0.5], color="#555555", lw=1.1)
    a.scatter([0.5], [0.5], s=9, color="#555555", edgecolor="black", lw=0.3)
    pg.text(xm + 10.5, y + 4.4, "median, 10-90% over settings", va="center", fontsize=fs.TXT)
    a = pg.ax(xm, y + 7.0, 9, 3.6); a.set_axis_off(); a.set_xlim(0, 1); a.set_ylim(0, 1)
    a.scatter([0.5], [0.5], marker="|", s=16, color="black", lw=0.9)
    pg.text(xm + 10.5, y + 8.8, "production setting", va="center", fontsize=fs.TXT)
    y2 = y + 16
    study_legend(pg, xm, y2, "Human", blocks["Human"])
    yb = study_legend(pg, xm + 36, y2, "Mouse", blocks["Mouse"])
    yb = max(yb, y2 + 4.4 * (len(blocks["Human"]["studies"]) + 1))
    family_legend(pg, xm, yb + 2, used_fams(blocks, fam_order), fam_col, colw=41)
    return pg.fig, axes


# ---------------------------------------------------------------- option 3
def heat_sd(blocks):
    """Heatmap cells (mean over studies of the study F1 averaged over references and sizes)
    and per cell type: between-study SD per classifier x threshold column (median, range over
    columns) and between-setting SD (SD of the row's heatmap cells)."""
    hm, sds = {}, []
    for org, b in blocks.items():
        d = b["d"]
        st = d.groupby(["label", "study", "method", "cutoff"]).f1.mean().reset_index()
        m = st.groupby(["label", "method", "cutoff"]).f1.mean().unstack(["method", "cutoff"])
        m = m.reindex(columns=pd.MultiIndex.from_product(
            [METHODS, sorted(d.cutoff.unique())]))
        hm[org] = m.reindex(b["labs"])
        bsd = st.groupby(["label", "method", "cutoff"]).f1.std()
        for l in b["labs"]:
            v = bsd.loc[l].dropna() if l in bsd.index.get_level_values(0) else pd.Series(dtype=float)
            sds.append(dict(organism=org, label=l, n_studies=int(st[st.label == l].study.nunique()),
                            study_sd_median=v.median() if len(v) else np.nan,
                            study_sd_min=v.min() if len(v) else np.nan,
                            study_sd_max=v.max() if len(v) else np.nan,
                            setting_sd=float(np.nanstd(hm[org].loc[l].values, ddof=1))))
    return hm, pd.DataFrame(sds)


def option3(blocks, fam_col, fam_order, hm, sds):
    W = 183
    probe = plt.figure()
    lw = {o: max(text_mm(probe, SHORT.get(l, l)) for l in b["labs"]) + 1 for o, b in blocks.items()}
    plt.close(probe)
    HW, HG, SW = 11, 1.5, 12
    TOP = 22
    nh, nm = len(blocks["Human"]["labs"]), len(blocks["Mouse"]["labs"])
    H = TOP + max(nh * ROW + 18, nm * ROW + 18 + 64)
    pg = Page(W, H)
    cmap, norm = mpl.colormaps["viridis"], mpl.colors.Normalize(0, 1)
    x0, axes = 1, []
    for org, b in blocks.items():
        xl = x0 + lw[org]
        label_column(pg, b, xl, TOP, fam_col, xl + 0.8)
        hx = xl + 4.5
        for j, m in enumerate(METHODS):
            ax = pg.ax(hx + j * (HW + HG), TOP, HW, len(b["labs"]) * ROW)
            ax.imshow(hm[org][m].values, cmap=cmap, norm=norm, aspect="auto", interpolation="none")
            for k in fam_breaks(b):
                ax.axhline(k - 0.5, color="white", lw=1.2)
            ax.set_yticks([])
            cuts = list(hm[org][m].columns)
            ax.set_xticks([-0.5, len(cuts) - 0.5]); ax.set_xticklabels(["0", f"{cuts[-1]:g}"])
            for sp_ in ax.spines.values():
                sp_.set_visible(False)
            tl = ax.get_xticklabels()
            tl[0].set_ha("left"); tl[1].set_ha("right")
            ax.tick_params(axis="x", length=0, pad=2)
            hd = pg.ax(hx + j * (HW + HG), TOP - 3.4, HW, 1.4)
            hd.add_patch(Rectangle((0, 0), 1, 1, color=fs.METHOD_COLORS[m], lw=0)); hd.set_axis_off()
            pg.text(hx + j * (HW + HG) + HW / 2, TOP - 4.6, fs.METHOD_NAMES[m].replace("scVI ", "scVI\n"),
                    ha="center", va="bottom", fontsize=fs.TXT, linespacing=0.95)
            axes.append(ax)
        pg.text(hx + 1.5 * (HW + HG), TOP + len(b["labs"]) * ROW + 10.5, "Threshold",
                ha="center", va="center", fontsize=fs.AX)
        sx = hx + 3 * (HW + HG) + 2.5
        ax = pg.ax(sx, TOP, SW, len(b["labs"]) * ROW)
        s = sds[sds.organism == org].set_index("label")
        for i, l in enumerate(b["labs"]):
            r = s.loc[l]
            if not np.isnan(r.study_sd_median):
                ax.plot([r.study_sd_min, r.study_sd_max], [i, i], color="black", lw=1.0)
                ax.scatter(r.study_sd_median, i, s=12, color="black", zorder=3)
            ax.scatter(r.setting_sd, i, s=14, marker="s", facecolor="white", edgecolor="#D55E00",
                       lw=1.0, zorder=4)
        for k in fam_breaks(b):
            ax.axhline(k - 0.5, color="#BBBBBB", lw=0.6)
        ax.set_ylim(len(b["labs"]) - 0.5, -0.5); ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_xlim(0, 0.5); ax.set_xticks([0, 0.4]); ax.set_xticklabels(["0", "0.4"])
        ax.set_xlabel("SD of F1")
        pg.text(sx + SW / 2, TOP - 4.6, "Spread", ha="center", va="bottom", fontsize=fs.TXT)
        axes.append(ax)
        pg.text(hx + (sx + SW - hx) / 2, 4, f"{org}, {len(b['studies'])} studies", ha="center",
                va="center", fontweight="bold", fontsize=fs.AX)
        pg.letter(max(x0 - 1, 0), 1, "A" if org == "Human" else "B")
        x0 = sx + SW + 2
    xm = 1 + lw["Human"] + 4.5 + 3 * (HW + HG) + 2.5 + SW + 2 + 6
    y = TOP + nm * ROW + 20
    # spread key
    a = pg.ax(xm, y - 1.8, 7, 3.6); a.set_axis_off(); a.set_xlim(0, 1); a.set_ylim(0, 1)
    a.plot([0.05, 0.95], [0.5, 0.5], color="black", lw=1.0); a.scatter([0.5], [0.5], s=12, color="black")
    pg.text(xm + 8.5, y, "between studies (median, range", va="center", fontsize=fs.TXT)
    pg.text(xm + 8.5, y + 4.2, "over classifier x threshold)", va="center", fontsize=fs.TXT)
    a = pg.ax(xm, y + 6.6, 7, 3.6); a.set_axis_off(); a.set_xlim(0, 1); a.set_ylim(0, 1)
    a.scatter([0.5], [0.5], s=14, marker="s", facecolor="white", edgecolor="#D55E00", lw=1.0)
    pg.text(xm + 8.5, y + 8.4, "between settings (row of heatmap)", va="center", fontsize=fs.TXT)
    # colour bar
    cy = y + 15
    pg.text(xm, cy, "Mean F1 over studies", fontweight="bold", va="center", fontsize=fs.TXT)
    cax = pg.ax(xm, cy + 3, 45, 2.6)
    cb = pg.fig.colorbar(mpl.cm.ScalarMappable(norm, cmap), cax=cax, orientation="horizontal",
                         ticks=[0, 0.5, 1])
    cb.ax.set_xticklabels(["0", "0.5", "1"]); cb.outline.set_linewidth(0.5)
    family_legend(pg, xm, cy + 14, used_fams(blocks, fam_order), fam_col, colw=41)
    return pg.fig, axes


def main():
    blocks, fam_col, fam_order = setup()
    dec = decompose(blocks)
    dec.to_csv(os.path.join(HERE, "variance_decomposition.tsv"), sep="\t", index=False, float_format="%.4f")
    sp = spread(blocks)
    sp.to_csv(os.path.join(HERE, "study_spread.tsv"), sep="\t", index=False, float_format="%.4f")
    hm, sds = heat_sd(blocks)
    sds.to_csv(os.path.join(HERE, "sd_summary.tsv"), sep="\t", index=False, float_format="%.4f")
    os.makedirs(OUTDIR, exist_ok=True)
    qa, outs = {}, {}
    for k, (fn, args) in {1: (option1, (dec,)), 2: (option2, (sp,)), 3: (option3, (hm, sds))}.items():
        fig, axes = fn(blocks, fam_col, fam_order, *args)
        out = os.path.join(OUTDIR, f"fig3_merge_option_{k}.png")
        qa[f"option_{k}"] = fs.save(fig, out, title_axes=axes)
        outs[out] = sha256(out)
    json.dump(qa, open(os.path.join(HERE, "layout_qa.json"), "w"), indent=1)
    for f in ("variance_decomposition.tsv", "study_spread.tsv", "sd_summary.tsv"):
        outs[os.path.join(HERE, f)] = sha256(os.path.join(HERE, f))
    prep = json.load(open(os.path.join(HERE, "prep_manifest.json")))
    commit = subprocess.run(["git", "-C", HERE, "rev-parse", "--short=12", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    ins = {p: sha256(p) for p in [IN, ORDER_TSV, *MAPS.values(), fs.PALETTE_TSV,
                                  os.path.join(os.path.dirname(HERE), "figstyle.py")]}
    json.dump({"script": "celltype_study_variance_drafts/plot_drafts.py", "git_commit": commit,
               "data_version": "census 2024-07-01",
               "runs": "homo_sapiens_three_classifier_cmc_only, mus_musculus_split_taxonomy",
               "run_at": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
               "production": PROD, "label_results": prep["inputs"], "inputs": ins,
               "outputs": outs,
               "max_abs_unassigned_share": float(dec["unassigned"].abs().max())},
              open(os.path.join(HERE, "manifest.json"), "w"), indent=1)
    print(dec.round(3).to_string())


if __name__ == "__main__":
    main()
