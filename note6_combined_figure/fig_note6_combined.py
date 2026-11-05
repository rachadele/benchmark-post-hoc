#!/usr/bin/env python3
"""DRAFT: one figure for sc-manuscript Supplementary Note 6 (would replace Figures S5 and S6 if approved).

A  References ordered by mean coverage-penalty score across classifiers. Mean subclass macro F1 across studies (studies weighted equally, 100 reference cells per type, threshold 0) per
   reference and classifier, human (reference_coverage/ranking.tsv) and mouse split run
   (reference_coverage/mouse_split_taxonomy/ranking.tsv). Filled marker: default score (the reference's own types);
   open marker joined by a line: coverage penalty (F1 = 0 for author types the reference lacks).
B  For each author type missing from at least one reference, the percent of its cells given each predicted label,
   averaged over the references lacking it and the three classifiers (absent_type_destinations/destinations.tsv);
   the top two labels are named if they hold at least MIN_SEG percent; grey is every other predicted label
   (at threshold 0 no cell is unknown, so grey holds no unknown calls). Bottom block: the same for mouse
   author-labelled microglia with each mouse reference (absent_type_destinations/microglia_by_reference.tsv),
   rows in panel A order; labels at or above MIN_SEG_MG percent are named.

Writes the PNG given by --png (default: sc-manuscript/assets/images/drafts/figS5_combined.png) and manifest.json here.
"""
import argparse, hashlib, json, sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BPH = HERE.parent
sys.path.insert(0, str(BPH))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.colors import to_rgb  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

RANK_HS = BPH / "reference_coverage/ranking.tsv"
RANK_MM = BPH / "reference_coverage/mouse_split_taxonomy/ranking.tsv"
DEST = BPH / "absent_type_destinations/destinations.tsv"
MG = BPH / "absent_type_destinations/microglia_by_reference.tsv"
DEFAULT_PNG = Path("/space/grp/rschwartz/rschwartz/sc-manuscript/assets/images/drafts/figS5_combined.png")
DATA_VERSION = ("census 2024-07-01; subclass, 100 reference cells per type, threshold 0; human "
                "homo_sapiens_three_classifier_cmc_only, mouse mus_musculus_split_taxonomy")
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
REF_NAMES = {"DAGA": "AnG", "DACCA": "ACC", "DDPCD": "DFC", "DPAC": "A1", "DPSCS": "S1", "DPVC": "V1",
             "HMCAS": "MCA (SMART-seq)", "WT-DSADAS": "SEA-AD DLPFC", "WT-MSADAS": "SEA-AD MTG",
             "STDFTD": "dlPFC (snRNA)", "AITAEAOMPMCCT": "Motor Cortex Atlas", "SRFACHR1": "Ctx & Hippo (10x)",
             "SRFACHRSV": "Ctx & Hippo (SS v4)", "WC": "Aggregated"}
TYPE_NAMES = {"T Cell": "T cell", "SMC": "Smooth muscle", "Hippocampal glutamatergic": "Hippocampal glut."}
LABEL_NAMES = {"Oligodendrocyte": "Oligo.", "Cortical glutamatergic": "Cortical glut.", "L2/3-6 IT": "L2/3-6 IT",
               "Endothelial": "Endoth."}
TYPE_ORDER = {"homo_sapiens": ["Pericyte", "SMC", "Immune", "T Cell", "Chandelier", "SNCG", "PAX6"],
              "mus_musculus": ["OPC", "Macrophage", "Neural stem cell", "Pericyte", "CA1-ProS", "CA3", "DG",
                               "Hippocampal glutamatergic"]}
MIN_SEG_MG = 5  # microglia block: name macrophage calls down to this percent
MIN_SEG = 20  # percent of a type's cells: the top two labels at or above this are named, the rest is grey
GREY = "#E6E6E6"
SHORT_NAMES = {"L2/3-6 IT": "IT", "Macrophage": "Mφ"}
VASCULAR = {"VLMC", "Endothelial", "Pericyte", "SMC"}


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def label_color(lab):
    if lab in VASCULAR:
        return fs.color("Vascular", "family")
    if lab in {"L5 ET", "L6 CT", "L5/6 NP", "L6b", "CT"}:
        return fs.color("deep layer non-IT")
    try:
        return fs.color(lab)
    except KeyError:
        return "#8C8C8C"


def text_color(hexcol):
    r, g, b = to_rgb(hexcol)
    return "white" if 0.299 * r + 0.587 * g + 0.114 * b < 0.55 else "black"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--png", type=Path, default=DEFAULT_PNG)
    a = p.parse_args()

    rk = pd.concat([pd.read_csv(RANK_HS, sep="\t").query("organism == 'homo_sapiens'"),
                    pd.read_csv(RANK_MM, sep="\t")])
    rk = rk[(rk.key == "subclass") & (rk.subsample_ref == 100) & rk.scheme.isin(["baseline", "penalized"])]
    dest = pd.read_csv(DEST, sep="\t")

    mg = pd.read_csv(MG, sep="\t")
    W, H = fs.FULL_W, 172 * fs.MM
    fig = plt.figure(figsize=(W, H))
    top, bottom, gap_org = 0.42, 0.62, 0.32

    # mean over classifiers, then over the references lacking the type (labels a reference never gave count as 0)
    w = dest.pivot_table(index=["organism", "absent_type", "reference", "method"], columns="predicted_label",
                         values="pct", aggfunc="sum", fill_value=0)
    mB = w.groupby(level=["organism", "absent_type"]).mean().stack()
    mB = mB[mB > 0]
    rowsB = [(org, t) for org in ["homo_sapiens", "mus_musculus"] for t in TYPE_ORDER[org]
             if (org, t) in mB.index.droplevel(2)]
    row_hB = (H - top - bottom - 2 * gap_org) / (len(rowsB) + mg.reference.nunique())

    # ---- A: reference performance ------------------------------------------------------------
    orders = {}
    for org in ["homo_sapiens", "mus_musculus"]:
        # order: mean coverage-penalty score across classifiers, highest first
        b = rk[(rk.organism == org) & (rk.scheme == "penalized")].groupby("reference").mean_macro_f1.mean()
        orders[org] = list(b.sort_values(ascending=False).index)
    n_mg = mg.reference.nunique()
    availB = H - top - bottom - 2 * gap_org
    row_h = row_hB
    axA_left, axA_w = 1.55, 1.75
    y_top = H - top
    axesA = []
    for org in ["homo_sapiens", "mus_musculus"]:
        order = orders[org]
        h = len(order) * row_h
        ax = fig.add_axes([axA_left / W, (y_top - h) / H, axA_w / W, h / H])
        for k, m in enumerate(METHODS):
            r = rk[(rk.organism == org) & (rk.method == m)].pivot_table(index="reference", columns="scheme",
                                                                        values="mean_macro_f1").loc[order]
            y = np.arange(len(order)) + (k - 1) * 0.24
            c = fs.METHOD_COLORS[m]
            for yi, (base, pen) in zip(y, r[["baseline", "penalized"]].to_numpy()):
                if base - pen > 0.004:
                    ax.plot([pen, base], [yi, yi], color=c, lw=0.9)
                    ax.plot(pen, yi, "o", ms=4, mfc="white", mec=c, mew=1.0)
            ax.plot(r.baseline, y, "o", ms=4, color=c, mec="none")
        ax.set_ylim(len(order) - 0.5, -0.5)
        ax.set_yticks(range(len(order)), [REF_NAMES[x] for x in order])
        ax.tick_params(axis="y", length=0)
        ax.set_xlim(0.69, 0.94)
        ax.set_xticks([0.7, 0.8, 0.9])
        ax.grid(axis="x", lw=0.5, alpha=0.35)
        ax.text(-0.02, 1.0, "Human" if org == "homo_sapiens" else "Mouse", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=fs.TXT, fontweight="bold")
        if org == "homo_sapiens":
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("Mean macro F1", fontsize=fs.AX)
        axesA.append(ax)
        y_top -= h + gap_org

    # ---- B: where cells of missing types went -------------------------------------------------
    mgm = (mg.pivot_table(index=["reference", "method"], columns="predicted_label", values="pct", fill_value=0)
           .groupby(level="reference").mean())
    blocks = [("Human", [(TYPE_NAMES.get(t, t), mB.loc[(o, t)]) for o, t in rowsB if o == "homo_sapiens"], MIN_SEG),
              ("Mouse", [(TYPE_NAMES.get(t, t), mB.loc[(o, t)]) for o, t in rowsB if o == "mus_musculus"], MIN_SEG),
              ("Mouse microglia by reference",
               [(REF_NAMES[r], mgm.loc[r]) for r in orders["mus_musculus"]], MIN_SEG_MG)]
    axB_left = 4.55
    axB_w = W - axB_left - 0.16
    y_top = H - top
    axesB = []
    for bi, (title, rows, min_seg) in enumerate(blocks):
        h = len(rows) * row_hB
        ax = fig.add_axes([axB_left / W, (y_top - h) / H, axB_w / W, h / H])
        rend = fig.canvas.get_renderer()
        for y, (t, s) in enumerate(rows):
            s = s[s > 0].sort_values(ascending=False)
            segs = [(lab, v) for lab, v in s.head(2).items() if v >= min_seg]  # the rest is grey
            x0 = 0
            for lab, v in segs:
                col = label_color(lab)
                ax.barh(y, v, left=x0, height=0.72, color=col, edgecolor="white", lw=0.6)
                name = LABEL_NAMES.get(lab, lab)
                seg_w = v / 100 * axB_w * fig.dpi  # segment width in display pixels
                for txt in [f"{name} {v:.0f}%", name, SHORT_NAMES.get(lab, name)]:
                    tx = ax.text(x0 + v / 2, y, txt, ha="center", va="center", fontsize=fs.TXT,
                                 color=text_color(col))
                    if tx.get_window_extent(rend).width <= seg_w - 4:
                        break
                    tx.remove()
                else:
                    raise RuntimeError(f"no label fits the {lab} segment of {t} ({v:.1f}%)")
                x0 += v
            ax.barh(y, 100 - x0, left=x0, height=0.72, color=GREY, edgecolor="white", lw=0.6)
        if bi == 1:
            ax.legend(handles=[Patch(color=GREY, label="All other predicted labels")], loc="lower right",
                      bbox_to_anchor=(1.0, 1.0), borderaxespad=0, borderpad=0, handlelength=0.9,
                      handletextpad=0.3)
        ax.set_xlim(0, 100)
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.set_yticks(range(len(rows)), [t for t, _ in rows])
        ax.tick_params(axis="y", length=0)
        ax.text(0, 1.0, title, transform=ax.transAxes, ha="left",
                va="bottom", fontsize=fs.TXT, fontweight="bold")
        for sp in ["left"]:
            ax.spines[sp].set_visible(False)
        ax.set_xticks([0, 50, 100])
        if bi < len(blocks) - 1:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("Cells given each label (%)", fontsize=fs.AX)
        axesB.append(ax)
        y_top -= h + gap_org

    fig.legend(handles=[Line2D([], [], color=fs.METHOD_COLORS[k], marker="o", ls="", ms=4.5, label=fs.METHOD_NAMES[k])
                        for k in METHODS] +
               [Line2D([], [], color="#555555", marker="o", ls="-", lw=0.9, ms=4.5, mfc="white", label="Coverage penalty")],
               loc="upper left", bbox_to_anchor=(0.02 / W, 1 - 0.02 / H), ncol=4, borderaxespad=0,
               handletextpad=0.2, columnspacing=0.9)
    fs.letter(fig, 0.02, H - 0.36, "A")
    fs.letter(fig, axB_left - 1.2, H - 0.36, "B")
    a.png.parent.mkdir(parents=True, exist_ok=True)
    qa = fs.save(fig, a.png, qa_json=HERE / "fig_layout_qa.json", title_axes=axesA + axesB)
    me = Path(__file__).resolve()
    ins = [RANK_HS, RANK_MM, DEST, MG, BPH / "figstyle.py", BPH / "manuscript_palette.tsv"]
    json.dump({"script": str(me), "script_sha256": sha256(me), "command": " ".join(sys.argv),
               "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"), "data_version": DATA_VERSION,
               "inputs_sha256": {str(f): sha256(f) for f in ins}, "output": str(a.png), "output_sha256": sha256(a.png),
               "layout_qa": qa}, open(HERE / "manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
