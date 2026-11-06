"""Shared manuscript figure style for benchmark-post-hoc producers.

Matches sc-manuscript Figure 4 (psychENCODE-reanalysis/bin/fig_de_agreement.py): figures drawn
at final print size (183 mm double column or 89 mm single column), Arial-like sans serif,
text >= 10 pt, axis titles >= 12 pt, panel letters 14 pt bold, thin spines, no top/right spines,
frameless legends, PNG at 600 dpi. Colours: manuscript_palette.tsv (see color()). check_layout() inspects the rendered figure (text sizes,
page bounds, overlapping text) and save() refuses to write a figure that fails.
"""
import json
import os

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

TXT, AX, LET = 10, 12, 14
MM = 1 / 25.4
FULL_W, HALF_W = 183 * MM, 89 * MM

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "font.size": TXT, "axes.labelsize": AX, "axes.titlesize": TXT,
    "xtick.labelsize": TXT, "ytick.labelsize": TXT, "legend.fontsize": TXT,
    "legend.title_fontsize": TXT, "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.spines.right": False, "axes.spines.top": False, "legend.frameon": False,
})

# Colours come from manuscript_palette.tsv (level, label, hex), the one palette for every
# sc-manuscript figure; R producers read the same TSV. Set MANUSCRIPT_PALETTE to override the path.
PALETTE_TSV = os.environ.get("MANUSCRIPT_PALETTE", os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "manuscript_palette.tsv"))
LEVELS = ("classifier", "subclass", "class", "family", "global")


def load_palette(path=PALETTE_TSV):
    """{level: {label: hex}} in file order."""
    import csv
    pal = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            pal.setdefault(row["level"], {})[row["label"]] = row["hex"]
    return pal


PALETTE = load_palette()


def color(label, level=None):
    """Hex for a label, matched case-insensitively. Without a level, the finest level that has
    the label wins (subclass, then class, family, global). KeyError if absent."""
    for lv in ([level] if level else LEVELS):
        for k, v in PALETTE.get(lv, {}).items():
            if k.lower() == str(label).lower():
                return v
    raise KeyError(f"{label!r} not in {PALETTE_TSV} (level={level})")


# Display names for cell types whose census label is misleading (labels in data and palette stay unchanged)
DISPLAY_NAMES = {"Neural stem cell": "Neural progenitor"}


def display(label):
    return DISPLAY_NAMES.get(label, label)


METHOD_NAMES = {"scvi_rf": "scVI RF", "scvi_knn": "scVI kNN", "seurat": "Seurat"}
METHOD_COLORS = {k: PALETTE["classifier"][v] for k, v in METHOD_NAMES.items()}
FAMILY_COLORS = dict(PALETTE["family"])
CLASS_COLORS = dict(PALETTE["class"])
SUBCLASS_COLORS = dict(PALETTE["subclass"])
ORGANISM_COLORS = {"homo_sapiens": "#2166AC", "mus_musculus": "#D6604D"}  # Figure 2
STUDY_COLORS = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#000000"]


def letter(fig, x_in, y_in, s):
    """Panel letter at (x, y) inches from the lower-left corner of the figure."""
    w, h = fig.get_size_inches()
    fig.text(x_in / w, y_in / h, s, fontsize=LET, fontweight="bold", va="top", ha="left")


def check_layout(fig, title_axes=None):
    """Rendered checks: every visible text >= 10 pt (axis titles of title_axes >= 12 pt),
    inside the page, and no two text boxes overlapping by more than 5% of the smaller."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    fb = fig.bbox
    title_axes = fig.axes if title_axes is None else title_axes
    titles = {id(a.xaxis.label) for a in title_axes} | {id(a.yaxis.label) for a in title_axes}
    skip = set()
    for a in fig.axes:
        for axis, (lo, hi) in ((a.xaxis, a.get_xlim()), (a.yaxis, a.get_ylim())):
            lo, hi = min(lo, hi), max(lo, hi)
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                if not a.axison or not (lo - 1e-9 <= tk.get_loc() <= hi + 1e-9):
                    skip.update({id(tk.label1), id(tk.label2)})
    fails, texts = [], []
    for t in fig.findobj(mpl.text.Text):
        if id(t) in skip or not t.get_visible() or not t.get_text().strip():
            continue
        floor = AX if id(t) in titles else TXT
        if t.get_fontsize() < floor - 1e-6:
            fails.append(f"text {t.get_text()!r} is {t.get_fontsize()} pt (< {floor})")
        bb = t.get_window_extent(r)
        if bb.x0 < fb.x0 - 1 or bb.x1 > fb.x1 + 1 or bb.y0 < fb.y0 - 1 or bb.y1 > fb.y1 + 1:
            fails.append(f"text {t.get_text()!r} extends beyond the page")
        texts.append((t.get_text(), bb))
    for i in range(len(texts)):
        for j in range(i + 1, len(texts)):
            a_, b_ = texts[i][1], texts[j][1]
            ov = max(0, min(a_.x1, b_.x1) - max(a_.x0, b_.x0)) * max(0, min(a_.y1, b_.y1) - max(a_.y0, b_.y0))
            if ov > 0.05 * min(a_.width * a_.height, b_.width * b_.height):
                fails.append(f"text {texts[i][0]!r} overlaps {texts[j][0]!r}")
    return {"n_text": len(texts), "width_mm": round(fig.get_size_inches()[0] * 25.4, 1),
            "height_mm": round(fig.get_size_inches()[1] * 25.4, 1), "failures": fails}


def save(fig, out_png, qa_json=None, title_axes=None, dpi=600):
    qa = check_layout(fig, title_axes)
    if qa_json:
        os.makedirs(os.path.dirname(os.path.abspath(qa_json)), exist_ok=True)
        json.dump(qa, open(qa_json, "w"), indent=2)
    if qa["failures"]:
        raise RuntimeError("Figure QA failed: " + "; ".join(qa["failures"]))
    fig.savefig(out_png, dpi=dpi, facecolor="white")
    plt.close(fig)
    return qa
