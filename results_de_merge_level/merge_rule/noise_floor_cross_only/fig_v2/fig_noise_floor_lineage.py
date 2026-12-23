#!/usr/bin/env python3
"""Merge-rule figure redrawn with lineage colours (Rachel, 2026-12-10).

Figure-only copy of figure() in ../noise_floor_cross_only.py. Reads only the cached tables copied into this folder
(candidates.tsv, pairs_all.tsv, percentiles.tsv, top10_assumed_distinct.tsv); no prediction files.
Changes: candidate pairs coloured by lineage (manuscript_palette.tsv) instead of CI classes; second p99 line for the
floor without the three highest pairs; caption written from the tables.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I fig_noise_floor_lineage.py
"""
import datetime as dt
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))  # benchmark-post-hoc
sys.path.insert(0, ROOT)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

GAIN_MIN = 0.02
OUT = f"{HERE}/fig_noise_floor_lineage.png"
SHORT = {"Endothelial": "Endo", "Pericyte": "PC", "Oligodendrocyte": "Oligo", "Astrocyte": "Astro",
         "Microglia": "Micro", "Chandelier": "Chand", "L2/3-6 IT": "IT"}
# lineage -> (legend label, palette level, palette label); glia and immune share one colour (no glia entry exists)
LINCOL = {"excitatory": ("Excitatory", "global", "Glutamatergic"),
          "inhibitory": ("Inhibitory", "global", "GABAergic"),
          "vascular": ("Vascular", "family", "Vascular"),
          "glia": ("Glia / immune", "global", "Non-neuronal"),
          "immune": ("Glia / immune", "global", "Non-neuronal")}
FLOOR = "#9E9E9E"
LINE = "#333333"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def short(t):
    return SHORT.get(t, t)


def lin_color(l):
    return fs.color(LINCOL[l][2], LINCOL[l][1])


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    ins = {k: f"{HERE}/{k}" for k in ("candidates.tsv", "pairs_all.tsv", "percentiles.tsv",
                                       "top10_assumed_distinct.tsv")}
    cand = pd.read_csv(ins["candidates.tsv"], sep="\t")
    pairs = pd.read_csv(ins["pairs_all.tsv"], sep="\t")
    pct = pd.read_csv(ins["percentiles.tsv"], sep="\t")
    top = pd.read_csv(ins["top10_assumed_distinct.tsv"], sep="\t")
    ad = pairs[pairs.assumed_distinct].reset_index(drop=True)
    X = {r.statistic: r.value for r in pct[pct.floor_set == "all 240"].itertuples()}
    X3 = pct.query("floor_set == 'without top 3' and statistic == 'p99'").value.item()
    t3 = top.head(3).copy()
    assert (cand.lineage_A == cand.lineage_B).all(), "candidate pair spans two lineages"
    assert len(ad) == 240

    show = cand[cand.named | (cand.s >= 0.5 * X["p99"])].sort_values("s").reset_index(drop=True)
    fig = plt.figure(figsize=(fs.FULL_W, fs.FULL_W * 0.95))
    gsp = fig.add_gridspec(1, 2, width_ratios=[1.35, 1], left=0.25, right=0.98, bottom=0.26, top=0.93, wspace=0.08)
    ax, bx = fig.add_subplot(gsp[0]), fig.add_subplot(gsp[1])
    rng = np.random.default_rng(0)
    y0 = -1.8
    v = 100 * ad.s.values
    ax.boxplot([v], positions=[y0], vert=False, widths=0.9, showfliers=False,
               medianprops=dict(color="black"), boxprops=dict(color="#555555"), whiskerprops=dict(color="#555555"),
               capprops=dict(color="#555555"))
    jit = rng.uniform(-0.35, 0.35, len(v))
    ax.scatter(v, y0 + jit, s=9, c=FLOOR, alpha=0.7, lw=0, zorder=3)
    for k, r in enumerate(t3.itertuples(), 1):
        i = ad.index[(ad.A == r.A) & (ad.B == r.B)].item()
        ax.scatter(100 * r.s, y0 + jit[i], s=14, c="black", lw=0, zorder=4)
        ax.text(100 * r.s, y0 + 0.5, str(k), ha="center", va="bottom")
    key = [f"{k} {short(r.A)}–{short(r.B)}" for k, r in enumerate(t3.itertuples(), 1)]
    ax.text(0.02, y0 - 0.65, ", ".join(key[:2]) + ",\n" + key[2], ha="left", va="top",
            transform=ax.get_yaxis_transform(), zorder=5, bbox=dict(facecolor="white", edgecolor="none", pad=1))

    for k, r in enumerate(show.itertuples()):
        col = lin_color(r.lineage_A)
        ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [k, k], color=col, lw=1.6)
        ax.scatter(100 * r.s, k, s=30, color=col, zorder=4, marker="o" if r.pass_rule else "D",
                   edgecolor="white", lw=0.4)
    top = len(show) - 0.3
    floors = [(100 * X["p95"], ":", 1.2, f"p95 {100 * X['p95']:.1f}%", "left", 3, top + 2.3),
              (100 * X["p99"], "--", 1.2, f"p99\n{100 * X['p99']:.1f}%", "left", 3, top),
              (100 * X3, (0, (4, 3)), 0.6, f"p99 w/o 1–3\n{100 * X3:.1f}%", "right", -3, top)]
    for x, ls, lw, lab, ha, dx, yl in floors:
        ax.axvline(x, color=LINE, lw=lw, ls=ls, zorder=1)
        ax.annotate(lab, (x, yl), xytext=(dx, 0), textcoords="offset points", color=LINE,
                    va="bottom", ha=ha)
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.2, 100)
    ax.set_xticks([0, 1, 3, 10, 30, 100], ["0", "1", "3", "10", "30", "100"])
    labs = [f"{short(r.A)} – {short(r.B)}" for r in show.itertuples()]
    ax.set_yticks(list(range(len(show))) + [y0], labs + [f"Assumed distinct\n({len(ad)} cross-lineage)"])
    ax.set_ylim(y0 - 2.9, len(show) + 3.3)
    ax.set_xlabel("Confusion, max of both directions (%)")

    for k, r in enumerate(show.itertuples()):
        low = r.f1_gain < GAIN_MIN
        bx.plot([r.f1_A, r.f1_B], [k, k], color="#BDBDBD", lw=1, zorder=1)
        bx.scatter([r.f1_A, r.f1_B], [k, k], s=22, facecolor="white", edgecolor="#555555", zorder=2)
        bx.scatter(r.f1_merged, k, s=40, color="#9E9E9E" if low else "black", marker="|", zorder=3, lw=2)
    bx.set_ylim(ax.get_ylim())
    bx.set_yticks([])
    bx.spines["left"].set_visible(False)
    bx.set_xlim(0.35, 1.02)
    bx.set_xlabel("Deployed F1")

    seen = [l for l in ("excitatory", "inhibitory", "vascular", "glia", "immune") if l in set(show.lineage_A)]
    labs_l = list(dict.fromkeys(LINCOL[l][0] for l in seen))
    h = [Line2D([], [], color=lin_color(next(l for l in seen if LINCOL[l][0] == n)), marker="o", ls="-", lw=1.6,
                ms=5) for n in labs_l]
    h += [Line2D([], [], color=FLOOR, marker="o", ls="", ms=4),
          Line2D([], [], color="#555555", marker="o", ls="", ms=5),
          Line2D([], [], color="#555555", marker="D", ls="", ms=5),
          Line2D([], [], color="#555555", marker="o", mfc="white", ls="", ms=5),
          Line2D([], [], color="black", marker="|", ls="", ms=8, mew=2),
          Line2D([], [], color="#9E9E9E", marker="|", ls="", ms=8, mew=2)]
    labs_l += ["Assumed distinct pair", "Passes (2+ studies > p99)", "Fails rule", "F1 each type",
               f"F1 merged, gain ≥ {GAIN_MIN}", f"F1 merged, gain < {GAIN_MIN}"]
    fig.legend(h, labs_l, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.0), handletextpad=0.4,
               columnspacing=1.0)
    H = fig.get_size_inches()[1]
    fs.letter(fig, 0.05, H - 0.05, "A")
    fs.letter(fig, fs.FULL_W * (0.25 + 0.73 * 1.35 / 2.35 + 0.01), H - 0.05, "B")
    fs.save(fig, OUT, qa_json=f"{HERE}/fig_noise_floor_lineage_qa.json")

    # caption, numbers from the tables
    def desc(k, r):
        n_ab, n_ba = int(r.n_cells_A_to_B), int(r.n_cells_B_to_A)
        src, dst, n, tot = (r.A, r.B, n_ab, r.n_cells_A) if n_ab >= n_ba else (r.B, r.A, n_ba, r.n_cells_B)
        return (f"{k}, {short(r.A)}–{short(r.B)}: {n} of {int(tot):,} {src} cells called {dst}, "
                f"{int(r.n_samples_confused)} sample{'s' if r.n_samples_confused != 1 else ''}, "
                f"all in {r.top_study} (s = {100 * r.s:.1f}%)")
    outl = "; ".join(desc(k, r) for k, r in enumerate(t3.itertuples(), 1))
    words = "zero one two three four five six seven eight nine ten".split()
    ng = int(show.pass_rule.sum())
    ng = words[ng].capitalize() if ng <= 10 else str(ng)
    cap = f"""# fig_noise_floor_lineage.png

![](fig_noise_floor_lineage.png)

**What it is.** Panel A shows, for each sibling candidate pair (rows, coloured by lineage), the confusion s (the larger of A to B and B to A, averaged per sample, then per study, then across studies) with its 95% bootstrap interval over samples within study, above the {len(ad)} cross-lineage assumed-distinct pairs (grey, bottom row), and panel B shows deployed F1 for the two types separately (open circles) and merged (bar).

**How to read it.** A pair sits outside the noise where its interval lies right of the dashed p99 line ({100 * X['p99']:.1f}%), the dotted line marks p95 ({100 * X['p95']:.1f}%), the thin dashed line marks p99 without the three numbered outliers ({100 * X3:.1f}%), circles pass the rule (s above p99 in two or more studies) and diamonds fail it, the x axis is linear below 1% and logarithmic above, and a black merged bar means merging gained at least {GAIN_MIN} F1 over the better single type.

**What it shows.** {ng} sibling pairs passed the rule, the p99 floor fell from {100 * X['p99']:.1f}% to {100 * X3:.1f}% without three one-study outliers: {outl}.

Source: `fig_noise_floor_lineage.py`; data `candidates.tsv`, `pairs_all.tsv`, `percentiles.tsv`, `top10_assumed_distinct.tsv` (copied from `../`). Colours: `benchmark-post-hoc/manuscript_palette.tsv` (excitatory = Glutamatergic, inhibitory = GABAergic, vascular = Vascular, glia/immune = Non-neuronal).
"""
    open(f"{HERE}/fig_noise_floor_lineage.md", "w").write(cap)
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01; human; scvi_rf; ref_500; cutoff 0; deployed whole_cortex; "
                               "relabel_2026-11-20 scoring; psychENCODE v2.2.0 DE labels (tables from ../manifest.json)",
               "palette_sha256": sha(fs.PALETTE_TSV),
               "inputs_sha256": {p: sha(p) for p in ins.values()},
               "outputs_sha256": {p: sha(p) for p in (OUT, f"{HERE}/fig_noise_floor_lineage.md")},
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{HERE}/manifest.json", "w"), indent=1)
    print(cap)


if __name__ == "__main__":
    main()
