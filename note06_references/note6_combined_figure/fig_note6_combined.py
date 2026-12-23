#!/usr/bin/env python3
"""DRAFT: one figure for sc-manuscript Supplementary Note 6 (would replace Figures S5 and S6 if approved).

A  References ordered by mean coverage-penalty score across classifiers. Mean subclass macro F1 across studies (studies weighted equally, 100 reference cells per type, threshold 0) per
   reference and classifier, human (reference_coverage/ranking.tsv) and mouse split run
   (reference_coverage/mouse_split_taxonomy/ranking.tsv). Filled marker: default score (the reference's own types);
   open marker joined by a line: coverage penalty (F1 = 0 for author types the reference lacks).
B  For each author type missing from at least one reference, the percent of its cells given each predicted label,
   averaged over the references lacking it and the three classifiers (absent_type_destinations/destinations.tsv);
   the top two labels are named if they hold at least MIN_SEG percent; grey is every other predicted label
   (at threshold 0 no cell is unknown, so grey holds no unknown calls).

Writes the PNG given by --png (default at ref 100: sc-manuscript/assets/images/drafts/figS5_combined.png; otherwise
<out_dir>/fig_note6_combined.png) and manifest.json in --out_dir (default here). --ref_size N reads ranking rows with
subsample_ref N and absent_type_destinations/ref<N>/destinations.tsv.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import MANUSCRIPT_DIR  # noqa: E402  (config/paths.env)
import argparse, hashlib, json, sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BPH = HERE.parent.parent
sys.path.insert(0, str(BPH))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.colors import to_rgb  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

RANK_HS = BPH / "note06_references/reference_coverage/ranking.tsv"
RANK_MM = BPH / "note06_references/reference_coverage/mouse_split_taxonomy/ranking.tsv"
DEST = BPH / "note06_references/absent_type_destinations/destinations.tsv"
DEFAULT_PNG = Path(f"{MANUSCRIPT_DIR}/assets/images/drafts/figS5_combined.png")
DATA_VERSION = ("census 2024-07-01; subclass, 100 reference cells per type, threshold 0; human "
                "homo_sapiens_three_classifier_cmc_only, mouse mus_musculus_split_taxonomy")
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
REF_NAMES = {"DAGA": "AnG", "DACCA": "ACC", "DDPCD": "DFC", "DPAC": "A1", "DPSCS": "S1", "DPVC": "V1",
             "HMCAS": "MCA (SMART-seq)", "WT-DSADAS": "SEA-AD DLPFC", "WT-MSADAS": "SEA-AD MTG",
             "STDFTD": "dlPFC (snRNA)", "AITAEAOMPMCCT": "Motor Cortex Atlas", "SRFACHR1": "Ctx & Hippo (10x)",
             "SRFACHRSV": "Ctx & Hippo (SS v4)", "WC": "Aggregated"}
TYPE_NAMES = {"T Cell": "T cell", "SMC": "Smooth muscle", "Hippocampal glutamatergic": "Hippocampal glut.",
              "Neural stem cell": "Neural progenitor"}
LABEL_NAMES = {"Oligodendrocyte": "Oligo.", "Cortical glutamatergic": "Cortical glut.", "L2/3-6 IT": "L2/3-6 IT",
               "Endothelial": "Endoth."}
TYPE_ORDER = {"homo_sapiens": ["Pericyte", "SMC", "Immune", "T Cell", "Chandelier", "SNCG", "PAX6"],
              "mus_musculus": ["OPC", "Macrophage", "Neural stem cell", "Pericyte", "CA1-ProS", "CA3", "DG",
                               "Hippocampal glutamatergic"]}
MIN_SEG = 20  # percent of a type's cells: the top two labels at or above this are named, the rest is grey
GREY = "#E6E6E6"
SHORT_NAMES = {"L2/3-6 IT": "IT"}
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
    p.add_argument("--png", type=Path, default=None,
                   help="output PNG; default sc-manuscript drafts/figS5_combined.png at ref 100, <out_dir>/fig_note6_combined.png otherwise")
    p.add_argument("--ref_size", type=int, default=100, help="reference cells per type; default 100")
    p.add_argument("--out_dir", type=Path, default=HERE,
                   help="folder for manifest.json and fig_layout_qa.json; default this script's folder")
    a = p.parse_args()
    global DEST, DATA_VERSION
    if a.ref_size != 100:
        # destinations from absent_type_destinations.py --ref_size N --out_dir ref<N> (cutoff column, use 0)
        DEST = BPH / f"absent_type_destinations/ref{a.ref_size}/destinations.tsv"
        DATA_VERSION = DATA_VERSION.replace("100 reference cells", f"{a.ref_size} reference cells")
    if a.png is None:
        a.png = DEFAULT_PNG if a.ref_size == 100 else a.out_dir / "fig_note6_combined.png"
    assert a.ref_size == 100 or "sc-manuscript" not in str(a.png.resolve()), "non-default ref size must not write to sc-manuscript"
    a.out_dir.mkdir(parents=True, exist_ok=True)

    rk = pd.concat([pd.read_csv(RANK_HS, sep="\t").query("organism == 'homo_sapiens'"),
                    pd.read_csv(RANK_MM, sep="\t")])
    rk = rk[(rk.key == "subclass") & (rk.subsample_ref == a.ref_size) & rk.scheme.isin(["baseline", "penalized"])]
    dest = pd.read_csv(DEST, sep="\t")
    if "cutoff" in dest:
        dest = dest[dest.cutoff == 0].drop(columns="cutoff")

    W, H = fs.FULL_W, 140 * fs.MM
    fig = plt.figure(figsize=(W, H))
    top, bottom, gap_org = 0.42, 0.62, 0.32

    # ---- A: reference performance ------------------------------------------------------------
    orders = {}
    for org in ["homo_sapiens", "mus_musculus"]:
        # order: mean coverage-penalty score across classifiers, highest first
        b = rk[(rk.organism == org) & (rk.scheme == "penalized")].groupby("reference").mean_macro_f1.mean()
        orders[org] = list(b.sort_values(ascending=False).index)
    n_rows = sum(len(o) for o in orders.values())
    avail = H - top - bottom - gap_org
    row_h = avail / n_rows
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
        # 0.69 to 0.94 holds every 100-cell value; widen only when a value falls outside (e.g. 500-cell Seurat DFC)
        vmin, vmax = rk.mean_macro_f1.min(), rk.mean_macro_f1.max()
        xlo = 0.69 if vmin >= 0.69 else vmin - 0.015
        xhi = 0.94 if vmax <= 0.94 else vmax + 0.01
        ax.set_xlim(xlo, xhi)
        ax.set_xticks([t for t in (0.6, 0.7, 0.8, 0.9) if xlo <= t <= xhi])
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
    # mean over classifiers, then over the references lacking the type (labels a reference never gave count as 0)
    w = dest.pivot_table(index=["organism", "absent_type", "reference", "method"], columns="predicted_label",
                         values="pct", aggfunc="sum", fill_value=0)
    m = w.groupby(level=["organism", "absent_type"]).mean().stack()
    m = m[m > 0]
    rowsB = [(org, t) for org in ["homo_sapiens", "mus_musculus"] for t in TYPE_ORDER[org]
             if (org, t) in m.index.droplevel(2)]
    nB = {org: sum(r[0] == org for r in rowsB) for org in ["homo_sapiens", "mus_musculus"]}
    row_hB = avail / sum(nB.values())
    axB_left = 4.55
    axB_w = W - axB_left - 0.16
    y_top = H - top
    axesB = []
    for org in ["homo_sapiens", "mus_musculus"]:
        rows = [r for r in rowsB if r[0] == org]
        h = len(rows) * row_hB
        ax = fig.add_axes([axB_left / W, (y_top - h) / H, axB_w / W, h / H])
        rend = fig.canvas.get_renderer()
        for y, (_, t) in enumerate(rows):
            s = m.loc[(org, t)].sort_values(ascending=False)
            segs = [(lab, v) for lab, v in s.head(2).items() if v >= MIN_SEG]  # the rest is grey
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
        if org == "mus_musculus":
            ax.legend(handles=[Patch(color=GREY, label="All other predicted labels")], loc="lower right",
                      bbox_to_anchor=(1.0, 1.0), borderaxespad=0, borderpad=0, handlelength=0.9,
                      handletextpad=0.3)
        ax.set_xlim(0, 100)
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.set_yticks(range(len(rows)), [TYPE_NAMES.get(t, t) for _, t in rows])
        ax.tick_params(axis="y", length=0)
        ax.text(0, 1.0, "Human" if org == "homo_sapiens" else "Mouse", transform=ax.transAxes, ha="left",
                va="bottom", fontsize=fs.TXT, fontweight="bold")
        for sp in ["left"]:
            ax.spines[sp].set_visible(False)
        if org == "homo_sapiens":
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xticks([0, 50, 100])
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
    qa = fs.save(fig, a.png, qa_json=a.out_dir / "fig_layout_qa.json", title_axes=axesA + axesB)
    me = Path(__file__).resolve()
    ins = [RANK_HS, RANK_MM, DEST, BPH / "figstyle.py", BPH / "manuscript_palette.tsv"]
    json.dump({"script": str(me), "script_sha256": sha256(me), "command": " ".join(sys.argv),
               "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"), "data_version": DATA_VERSION,
               "inputs_sha256": {str(f): sha256(f) for f in ins},
               "inputs_ingested": {str(f): datetime.fromtimestamp(f.stat().st_mtime).astimezone().isoformat(timespec="seconds")
                                   for f in ins}, "output": str(a.png), "output_sha256": sha256(a.png),
               "layout_qa": qa}, open(a.out_dir / "manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
