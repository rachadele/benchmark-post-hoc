#!/usr/bin/env python3
"""MetaNeighborUS one-vs-best per cell type, human (A) and mouse (B) (Rachel, 2026-12-11: "can u make a figure").
Reads ../metaneighbor_ovb/ovb_types.tsv and ovb_events.tsv (written by summarize_ovb.py); does not rerun MetaNeighbor.
One row per harmonized type ("unknown" left out; coarse labels marked *), grouped by family_cell_type (column `family`,
taken by summarize_ovb.py from the pipeline rename tables), family colours from manuscript_palette.tsv.
x: mean_auroc_vs_top_runnerup (mean one-vs-best AUROC of the type against its usual runner-up).
Grey dots: the single study-pair AUROCs behind the filled marker (queries plus references), oriented as in
summarize_ovb.py (AUROC of the type over the runner-up).
Writes merge_rule_metaneighbor.png, .md and _manifest.json beside this script (overwritten on each run).
Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I merge_rule_metaneighbor.py
"""
import datetime as dt
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd

FIG = os.path.dirname(os.path.abspath(__file__))
MR = os.path.dirname(FIG)
ROOT = os.path.dirname(MR)
sys.path.insert(0, ROOT)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.transforms as mtransforms  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

OVB = os.path.join(MR, "metaneighbor_ovb")
TYPES, EVENTS = f"{OVB}/ovb_types.tsv", f"{OVB}/ovb_events.tsv"
OUT, CAP, MAN = (f"{FIG}/merge_rule_metaneighbor{s}" for s in (".png", ".md", "_manifest.json"))
XLO, XHI = 0.3, 1.0
# family_cell_type -> family label in manuscript_palette.tsv (same colours as merge_rule_human.png)
FAMPAL = {"glutamatergic neuron": "Glutamatergic", "GABAergic interneuron": "GABAergic",
          "brain vascular cell": "Vascular", "immune": "Immune", "central nervous system macrophage": "CNS macrophage",
          "microglial cell": "Microglia", "astrocyte": "Astrocyte", "oligodendrocyte": "Oligodendrocyte",
          "oligodendrocyte precursor cell": "OPC", "neural stem cell": "Neural stem cell", "neuron": "Neuron"}
FAMFALLBACK = {"Neuron": "#DDDDDD"}  # mouse coarse "Neuron": no family colour in the palette
FAMNAME = {"CNS macrophage": "CNS\nmacrophage", "Oligodendrocyte": "Oligo-\ndendrocyte",
           "Neural stem cell": "Neural\nprogenitor"}
OPEN, FILLED, DOT, LINE = "#333333", "#333333", "#B0B0B0", "#9E9E9E"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def rows_for(types, org):
    t = types[(types.organism == org) & (types.type != "unknown")]
    q = t[t.variant == org].set_index("type")
    r = t[t.variant == f"{org}_with_ref"].set_index("type")
    out = []
    for a in sorted(set(q.index) | set(r.index)):
        fam = (r.family if a in r.index else q.family)[a]
        coarse = bool((r.coarse if a in r.index else q.coarse)[a])
        out.append(dict(type=a, family=fam, pal=FAMPAL[fam], coarse=coarse,
                        q=q.mean_auroc_vs_top_runnerup.get(a, np.nan), r=r.mean_auroc_vs_top_runnerup.get(a, np.nan),
                        ru_q=q.top_runnerup.get(a, np.nan), ru_r=r.top_runnerup.get(a, np.nan)))
    d = pd.DataFrame(out)
    famorder = [f for f in FAMPAL.values() if f in set(d.pal)]
    d["fo"] = d.pal.map({f: i for i, f in enumerate(famorder)})
    d["rs"] = d.r.fillna(d.q).fillna(9)  # untested rows last in their family
    d = d.sort_values(["fo", "rs", "type"]).reset_index(drop=True)
    d["y"] = np.arange(len(d))[::-1].astype(float)  # first row on top
    return d, famorder


def study_pairs(ev, d, org):
    """Single study-pair AUROCs of each type against its with-reference runner-up, oriented to the type."""
    e = ev[(ev.variant == f"{org}_with_ref") & ev.test_has_a]
    pts = []
    for r in d.dropna(subset=["ru_r"]).itertuples():
        m = e[(e.type_a == r.type) & (((e.best == r.type) & (e.second == r.ru_r)) |
                                      ((e.best == r.ru_r) & (e.second == r.type)))]
        v = np.where(m.best == r.type, m.auroc, 1 - m.auroc)
        assert abs(v.mean() - r.r) < 1e-3, (r.type, v.mean(), r.r)
        pts.append(pd.DataFrame(dict(type=r.type, y=r.y, auroc=v)))
    return pd.concat(pts, ignore_index=True)


def ru_label(r):
    if pd.isna(r.ru_r):
        return f"vs {r.ru_q}" if pd.notna(r.ru_q) else ""
    if pd.notna(r.ru_q) and r.ru_q != r.ru_r:
        return f"vs {r.ru_r} ({r.ru_q})"
    return f"vs {r.ru_r}"


def panel(fig, ax, d, famorder, pts, rng):
    ax.set_xlim(XLO, XHI)
    ax.set_ylim(-0.7, len(d) - 0.3)
    inside = pts[pts.auroc >= XLO]
    ax.scatter(inside.auroc, inside.y + rng.uniform(-0.22, 0.22, len(inside)), s=4, color=DOT, alpha=0.5,
               lw=0, zorder=1)
    ax.axvline(0.5, color="#333333", ls="--", lw=1, zorder=0)
    for r in d.itertuples():
        if pd.isna(r.q) and pd.isna(r.r):
            ax.text(0.65, r.y, "one study", color=LINE, va="center", ha="center", fontsize=fs.TXT)
            continue
        xs = [x for x in (r.q, r.r) if pd.notna(x)]
        ax.plot([min(xs), max(xs)], [r.y, r.y], color=LINE, lw=0.8, zorder=2)
        if pd.notna(r.q):
            ax.scatter(r.q, r.y, s=34, facecolor="white", edgecolor=OPEN, lw=1.1, zorder=3)
        if pd.notna(r.r):
            ax.scatter(r.r, r.y, s=34, color=FILLED, zorder=4)
        ax.text(1.05, r.y, ru_label(r), transform=mtransforms.blended_transform_factory(ax.transAxes, ax.transData),
                va="center", ha="left", color="#555555", fontsize=fs.TXT)
    ax.set_yticks(d.y)
    ax.set_yticklabels([fs.display(t) + ("*" if c else "") for t, c in zip(d.type, d.coarse)])
    ax.tick_params(axis="y", length=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xticks([0.3, 0.5, 0.7, 0.9, 1.0])
    ax.set_xlabel("Mean AUROC against runner-up type")
    ax.text(0.5, len(d) - 0.3, "chance", ha="center", va="bottom", color="#333333", fontsize=fs.TXT)
    # family sidebar left of the tick labels, family names left of the sidebar
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    x_tick = min(t.get_window_extent(rend).x0 for t in ax.get_yticklabels())
    inv = ax.transAxes.inverted()
    xs1 = inv.transform((x_tick - 6, 0))[0]
    xs0 = inv.transform((x_tick - 6 - 0.012 * fig.bbox.width, 0))[0]
    tr = mtransforms.blended_transform_factory(ax.transAxes, ax.transData)
    for f in famorder:
        ys = d.y[d.pal == f]
        ax.add_patch(Rectangle((xs0, ys.min() - 0.42), xs1 - xs0, ys.max() - ys.min() + 0.84, transform=tr,
                               color=FAMFALLBACK.get(f) or fs.color(f, "family"), lw=0, clip_on=False))
        ax.text(xs0 - 0.01, (ys.min() + ys.max()) / 2, FAMNAME.get(f, f), transform=tr, ha="right",
                va="center", color="#333333", fontsize=fs.TXT, linespacing=0.95)


def main():
    types = pd.read_csv(TYPES, sep="\t")
    ev = pd.read_csv(EVENTS, sep="\t")
    rng = np.random.default_rng(0)
    data = {o: rows_for(types, o) for o in ("human", "mouse")}
    pts = {o: study_pairs(ev, data[o][0], o) for o in data}
    for o, (d, _) in data.items():
        assert d[["q", "r"]].stack().between(XLO, XHI).all(), f"{o}: mean outside x range"
    n = max(len(d) for d, _ in data.values())
    W = 17.0
    fig = plt.figure(figsize=(W, 0.3 * n + 2.2))
    axes = [fig.add_axes([2.8 / W, 0.14, 3.4 / W, 0.8]), fig.add_axes([11.3 / W, 0.14, 3.4 / W, 0.8])]
    for ax, o in zip(axes, data):
        d, fo = data[o]
        h = 0.8 * (len(d) + 0.4) / (n + 0.4)  # same row spacing in both panels
        ax.set_position([ax.get_position().x0, 0.94 - h, 3.4 / W, h])
        panel(fig, ax, d, fo, pts[o], rng)
    fig.text(0.008, 0.985, "A", fontsize=fs.LET, fontweight="bold", va="top")
    fig.text(0.5, 0.985, "B", fontsize=fs.LET, fontweight="bold", va="top")
    fig.text(0.03, 0.985, "Human", fontsize=fs.AX, va="top")
    fig.text(0.522, 0.985, "Mouse", fontsize=fs.AX, va="top")
    hd = [Line2D([], [], marker="o", ls="", ms=6.5, mfc="white", mec=OPEN, mew=1.1),
          Line2D([], [], marker="o", ls="", ms=6.5, color=FILLED),
          Line2D([], [], marker="o", ls="", ms=3, color=DOT)]
    fig.legend(hd, ["Queries only", "Queries and references", "One study pair"], loc="lower center",
               ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.005))
    qa = fs.save(fig, OUT, dpi=300)

    # caption numbers
    def stats(o):
        d = data[o][0]
        t = d.dropna(subset=["r"])
        lo, hi = t.loc[t.r.idxmin()], t.loc[t.r.idxmax()]
        both = d.dropna(subset=["q", "r"])
        return dict(n=len(d), n_r=len(t), lo=lo, hi=hi, below=t[t.r < 0.5], n_both=len(both),
                    n_up=int((both.r > both.q).sum()), one=list(d[d.q.isna() & d.r.isna()].type),
                    hidden=int((pts[o].auroc < XLO).sum()), npts=len(pts[o]))
    s = {o: stats(o) for o in data}
    hs, mm = s["human"], s["mouse"]
    fmt = lambda b: ", ".join(f"{r.type} ({r.r:.2f} vs {r.ru_r})" for r in b.itertuples())  # noqa: E731
    cap = f"""# MetaNeighbor one-vs-best AUROC per cell type

![](merge_rule_metaneighbor.png)

The figure shows, for each harmonized cell type in human (A, {hs['n']} types) and mouse (B, {mm['n']} types), the mean MetaNeighborUS one-vs-best AUROC of the type against the type it was most often confused with (runner-up), from queries only (open circle) and from queries plus Census references (filled circle), with rows grouped by family_cell_type (sidebar) and sorted by the filled value within each family. Each AUROC compares the best and second-best match of a type trained in one study and tested in another, 0.5 (dashed line) means the two could not be told apart, grey dots are single study pairs with references ({hs['hidden']} of {hs['npts']} human and {mm['hidden']} of {mm['npts']} mouse values below 0.3 are not drawn), the text at right names the runner-up with references (queries-only runner-up in brackets where it differs), and "one study" marks types found in a single study ({', '.join(hs['one'] + mm['one']) or 'none'}), which cannot be tested. With references, the mean ranged from {hs['lo'].r:.2f} ({hs['lo'].type} vs {hs['lo'].ru_r}) to {hs['hi'].r:.2f} ({hs['hi'].type} vs {hs['hi'].ru_r}) in human and from {mm['lo'].r:.2f} ({mm['lo'].type} vs {mm['lo'].ru_r}) to {mm['hi'].r:.2f} ({mm['hi'].type} vs {mm['hi'].ru_r}) in mouse, fell below 0.5 for {fmt(pd.concat([hs['below'], mm['below']]))}, and rose after adding references for {hs['n_up']} of {hs['n_both']} human and {mm['n_up']} of {mm['n_both']} mouse types tested both ways.

Source: `merge_rule_metaneighbor.py` from `../metaneighbor_ovb/ovb_types.tsv` (column `mean_auroc_vs_top_runnerup`) and `ovb_events.tsv`; label "unknown" left out; * marks coarse labels from studies without subclass labels. Colours: `benchmark-post-hoc/manuscript_palette.tsv` (family level; mouse Neuron grey, not in the palette). Hashes: `merge_rule_metaneighbor_manifest.json`.
"""
    open(CAP, "w").write(cap)
    json.dump(dict(created=dt.datetime.now().astimezone().isoformat(timespec="seconds"),
                   data_version="metaneighbor_ovb @ benchmark-post-hoc 839ed54; metaneighbor-analysis a7b9e3e",
                   inputs={p: sha(p) for p in (TYPES, EVENTS, os.path.join(ROOT, "manuscript_palette.tsv"))},
                   outputs={OUT: sha(OUT)}, script_sha256=sha(os.path.abspath(__file__)), qa=qa),
              open(MAN, "w"), indent=2)
    print(cap)


if __name__ == "__main__":
    main()
