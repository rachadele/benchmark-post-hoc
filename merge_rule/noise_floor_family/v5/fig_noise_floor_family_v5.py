#!/usr/bin/env python3
"""v5 (Rachel, 2026-12-10, unattended task): adds panel C, DE reproducibility across PsychENCODE cohorts for each type
of the pair (dots, same colours as B) and for the merged type (black bar), on matched cohort pairs, from
../../de_reproducibility/merge_vs_members.tsv. Rows, sidebar and family names as v4. Copied from ../v4.

v4 (Rachel, 2026-12-10: "instead of a legend for the families just write the name next to the left sidebar"):
each family name is written beside its sidebar block (rotated along the strip, or horizontal below a block too short
for it) and the family entries are gone from the legend. Copied from ../v3/fig_noise_floor_family_v3.py.

v3 of fig_noise_floor_family.png (Rachel, 2026-12-10: "can we color the left sidebar by family?").

v3: rows are grouped by family (families top to bottom in FAMSHORT order, by confusion within a family) and a narrow
strip at the far left of panel A carries one colour block per family (same family colours as the CI bars). Family names
appeared once, in the legend (v3 only). Otherwise as v2:

No row is highlighted: the yellow band and bold label on PC - VLMC are gone; every candidate row has the same plain
styling, sorted by confusion as before. Everything else is unchanged. figure() is copied from ../noise_floor_family.py
with the highlight removed; constants (palette, short names, families) come from importing that script.
Reads only the cached tables in .. (assumed_distinct_pairs.tsv, top5_assumed_distinct.tsv, candidates.tsv, floor.tsv,
de_types.tsv); does not recompute the bootstrap or read prediction or count files.
Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I fig_noise_floor_family_v4.py
"""
import datetime as dt
import hashlib
import importlib.util
import json
import os
import sys

import matplotlib.transforms as mtransforms
import numpy as np
from matplotlib.patches import Rectangle
import pandas as pd

V5 = os.path.dirname(os.path.abspath(__file__))
HERE = os.path.dirname(V5)  # noise_floor_family: cached tables
DR = os.path.join(os.path.dirname(HERE), "de_reproducibility")
_spec = importlib.util.spec_from_file_location("nff", f"{HERE}/noise_floor_family.py")
nff = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nff)
fs, plt, Line2D = nff.fs, nff.plt, nff.Line2D
FAMPAL, FAMSHORT, FALLBACK, FLOOR, LINE, short = nff.FAMPAL, nff.FAMSHORT, nff.FALLBACK, nff.FLOOR, nff.LINE, nff.short


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def label_blocks(fig, ax, tr, blocks, x_strip=0.012, w_strip=0.018):
    """Write each family name beside its sidebar block (v4). Rotated 90 degrees along the strip when it fits inside
    the block's height and left of the tick labels; otherwise horizontal, just below the block. Text stays at the
    figure's default 10 pt; asserts the text is inside the figure and clear of every y tick label."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    ticks = [t.get_window_extent(r) for t in ax.get_yticklabels() if t.get_text()]
    fbox = fig.bbox
    placed = []
    for name, lo, hi in blocks:
        ylo, yhi = tr.transform((0, lo - 0.42))[1], tr.transform((0, hi + 0.42))[1]
        t = fig.text(x_strip + w_strip + 0.006, (lo + hi) / 2, name, transform=tr, rotation=90, ha="left",
                     va="center", color="#333333")
        bb = t.get_window_extent(r)
        if bb.height > (yhi - ylo) or any(bb.overlaps(k) for k in ticks):
            t.remove()
            t = fig.text(x_strip, lo - 0.5, name, transform=tr, ha="left", va="top", color="#333333")
            bb = t.get_window_extent(r)
        assert not any(bb.overlaps(k) for k in ticks), f"family label {name} overlaps a tick label"
        assert not any(bb.overlaps(p) for p in placed), f"family label {name} overlaps another family label"
        assert bb.x0 >= fbox.x0 and bb.x1 <= fbox.x1 and bb.y0 >= fbox.y0 and bb.y1 <= fbox.y1, f"{name} clipped"
        placed.append(bb)
    return placed


def figure(ad, top5, cand, X99, ptab, groups, nde, mvm):
    out, capf = f"{V5}/fig_noise_floor_family.png", f"{V5}/fig_noise_floor_family.md"
    show = cand[(cand.s >= 0.5 * X99) | cand.above_floor_2plus]
    famorder = [f for f in FAMSHORT if f in set(show.family_A)]
    # row 0 is at the bottom: first family on top, highest confusion on top within each family
    show = pd.concat([show[show.family_A == f].sort_values("s") for f in famorder[::-1]]).reset_index(drop=True)
    types = []
    for f in famorder:
        for r in show[show.family_A == f].sort_values("s", ascending=False).itertuples():
            for t, v in ((r.A, r.f1_A), (r.B, r.f1_B)):
                if pd.notna(v) and t not in types:
                    types.append(t)
    tcol = {t: (FALLBACK[t], "fallback") if t in FALLBACK else (fs.color(t, "class"), "palette") for t in types}
    for f in famorder:
        cs = [tcol[t][0] for t in types if t in set(show[show.family_A == f][["A", "B"]].values.ravel())]
        assert len(cs) == len(set(cs)), f"repeated colour within {f}"

    W = fs.FULL_W * 1.3
    fig = plt.figure(figsize=(W, fs.FULL_W * (0.62 + 0.04 * len(show))))
    gsp = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1], left=0.2, right=0.92, bottom=0.25, top=0.96, wspace=0.16)
    ax, bx, cx = fig.add_subplot(gsp[0]), fig.add_subplot(gsp[1]), fig.add_subplot(gsp[2])
    rng = np.random.default_rng(0)
    y0 = -1.8
    v = 100 * ad.s.values
    ax.boxplot([v], positions=[y0], vert=False, widths=0.9, showfliers=False, medianprops=dict(color="black"),
               boxprops=dict(color="#555555"), whiskerprops=dict(color="#555555"), capprops=dict(color="#555555"))
    jit = pd.Series(rng.uniform(-0.35, 0.35, len(v)), index=ad.index)
    ax.scatter(v, y0 + jit.values, s=9, c=FLOOR, alpha=0.7, lw=0, zorder=3)
    # name the floor pairs at or above the noise floor (at most three), as fig_v4: highest below, second above,
    # third below and ending just left of the noise-floor line so no label crosses it
    out_pairs = top5[top5.s >= X99].head(3)
    place = [("left", "top", -0.55, None), ("left", "bottom", 0.5, None), ("right", "top", -0.55, 100 * X99)]
    for (ha, va, dy, xl), r in zip(place, out_pairs.itertuples()):
        i = ad.index[(ad.A == r.A) & (ad.B == r.B)].item()
        ax.scatter(100 * r.s, y0 + jit[i], s=14, c="black", lw=0, zorder=4)
        ax.annotate(f"{short(r.A)}–{short(r.B)}", (100 * r.s if xl is None else xl, y0 + dy),
                    xytext=(-4 if xl is not None else -2, 0), textcoords="offset points", ha=ha, va=va, zorder=5)
    for k, r in enumerate(show.itertuples()):
        col = fs.color(FAMPAL[r.family_A], "family")
        ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [k, k], color=col, lw=1.6)
        ax.scatter(100 * r.s, k, s=30, color=col, zorder=4, marker="o" if r.above_floor_2plus else "D",
                   edgecolor="white", lw=0.4)
    tr = mtransforms.blended_transform_factory(fig.transFigure, ax.transData)
    for f in famorder:
        ks = show.index[show.family_A == f]
        fig.add_artist(Rectangle((0.012, ks.min() - 0.42), 0.018, ks.max() - ks.min() + 0.84, transform=tr,
                                 color=fs.color(FAMPAL[f], "family"), lw=0, clip_on=False))
    ax.axvline(100 * X99, color=LINE, lw=1.2, ls="--", zorder=1)
    ax.annotate(f"Noise floor {100 * X99:.1f}%", (100 * X99, len(show) - 0.3), xytext=(-3, 0),
                textcoords="offset points", color=LINE, va="bottom", ha="right")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.2, 100)
    ax.set_xticks([0, 1, 3, 10, 30, 100], ["0", "1", "3", "10", "30", "100"])
    ax.set_yticks(list(range(len(show))) + [y0], [f"{short(r.A)} – {short(r.B)}" for r in show.itertuples()]
                  + [f"Pairs that should\nbe distinct ({len(ad)})"])
    ax.set_ylim(y0 - 1.6, len(show) + 1.2)
    ax.set_xlabel("Confusion, max of both directions (%)")

    for k, r in enumerate(show.itertuples()):
        f_ = [(t, f) for t, f in ((r.A, r.f1_A), (r.B, r.f1_B)) if pd.notna(f)]
        bx.plot([f for _, f in f_] + [r.f1_merged], [k] * (len(f_) + 1), color="#BDBDBD", lw=1, zorder=1)
        for t, f in f_:
            bx.scatter(f, k, s=26, facecolor=tcol[t][0], edgecolor="#333333", lw=0.6, zorder=2)
        bx.scatter(r.f1_merged, k, s=40, color="black", marker="|", zorder=3, lw=2)
    bx.set_ylim(ax.get_ylim())
    bx.set_yticks([])
    bx.spines["left"].set_visible(False)
    lo = min(0.4, np.floor(10 * np.nanmin(show[["f1_A", "f1_B", "f1_merged"]].values)) / 10)
    bx.set_xlim(lo - 0.05, 1.02)
    bx.set_xlabel("Deployed F1")

    # C: DE reproducibility (mean Spearman rho of moderated t between cohort pairs), matched cohort pairs
    mv = {frozenset(m.split(" + ")): r for m, r in zip(mvm.members, mvm.itertuples())}
    crow = []
    for k, r in enumerate(show.itertuples()):
        m = mv.get(frozenset({short(r.A), short(r.B)}))
        assert m is not None, f"no reproducibility row for {short(r.A)} + {short(r.B)}"
        if not m.n_matched_pairs:
            crow.append((short(r.A), short(r.B), 0, np.nan, np.nan, np.nan))
            continue
        d = mvm.set_index("members").loc[m.members]
        va, vb, vm = d[f"rho_{short(r.A)}"], d[f"rho_{short(r.B)}"], d["rho_merged"]
        crow.append((short(r.A), short(r.B), int(m.n_matched_pairs), va, vb, vm))
        cx.plot([va, vb, vm], [k] * 3, color="#BDBDBD", lw=1, zorder=1)
        for t, v_ in ((r.A, va), (r.B, vb)):
            assert t in tcol or pd.isna(v_), f"{t} has reproducibility but no colour"
            cx.scatter(v_, k, s=26, facecolor=tcol.get(t, ("none",))[0], edgecolor="#333333", lw=0.6, zorder=2)
        cx.scatter(vm, k, s=40, color="black", marker="|", zorder=3, lw=2)
        cx.annotate(f"{int(m.n_matched_pairs)}", (1.0, k), xycoords=("axes fraction", "data"), xytext=(2, 0),
                    textcoords="offset points", va="center", ha="left", color="#555555")
    cx.set_ylim(ax.get_ylim())
    cx.set_yticks([])
    cx.spines["left"].set_visible(False)
    cv = np.array([v for c in crow for v in c[3:]], dtype=float)
    cx.set_xlim(max(0, np.floor(20 * np.nanmin(cv)) / 20 - 0.03), np.ceil(20 * np.nanmax(cv)) / 20 + 0.02)
    cx.set_xlabel("DE reproducibility (ρ)")
    cx.annotate("Cohort\npairs", (1.0, len(show) - 0.3), xycoords=("axes fraction", "data"), xytext=(2, 0),
                textcoords="offset points", va="bottom", ha="left", color="#555555")

    h = [Line2D([], [], color=FLOOR, marker="o", ls="", ms=4),
          Line2D([], [], color="#555555", marker="o", ls="", ms=5),
          Line2D([], [], color="#555555", marker="D", ls="", ms=5),
          Line2D([], [], color="black", marker="|", ls="", ms=8, mew=2)]
    labs = ["Pair that should be distinct", "Above the noise floor in 2 or more studies",
             "Above the noise floor in fewer than 2 studies", "If merged (B, C)"]
    H = fig.get_size_inches()[1]
    fig.legend(h, labs, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.95 / H + 0.01), handletextpad=0.4,
               columnspacing=1.0)
    ht = [Line2D([], [], marker="o", ls="", ms=5.5, mfc=tcol[t][0], mec="#333333", mew=0.6) for t in types]
    fig.legend(ht, [short(t) for t in types], loc="lower center", ncol=6, bbox_to_anchor=(0.5, 0.0),
               handletextpad=0.2, columnspacing=0.8, title="Each type (B, C), coloured by cell type")
    label_blocks(fig, ax, tr, [(FAMSHORT[f], show.index[show.family_A == f].min(),
                                show.index[show.family_A == f].max()) for f in famorder])
    fs.letter(fig, 0.05, H - 0.05, "A")
    fs.letter(fig, W * (bx.get_position().x0 + 0.005), H - 0.05, "B")
    fs.letter(fig, W * (cx.get_position().x0 + 0.005), H - 0.05, "C")
    fs.save(fig, out, qa_json=f"{V5}/fig_noise_floor_family_qa.json")

    p = ptab.set_index(["floor_set", "statistic"]).value
    words = "zero one two three four five six seven eight nine ten".split()
    npass = int(show.above_floor_2plus.sum())
    outs = ", ".join(f"{short(r.A)}–{short(r.B)}" for r in out_pairs.itertuples())
    cap = f"""# fig_noise_floor_family.png

![](fig_noise_floor_family.png)

**What it is.** Panel A shows the confusion between the two types of each candidate pair (types that share a family_cell_type in the pipeline rename table; larger of the two directions, averaged per sample, then per study, then across studies; line: 95% bootstrap interval over samples; colour: family, also shown as the sidebar left of the labels, where rows of one family form a block named beside it) above the {len(ad)} pairs of types from different families, which should be distinct (grey). Panel B shows deployed F1 for each type (dots coloured by cell type) and if merged (black bar); deployed whole-cortex reference only. Panel C shows how reproducible PsychENCODE DE is for each type and the merged type (Spearman ρ of per-cohort limma moderated t between pairs of cohorts, averaged per contrast and then over age, sex and disorder contrasts, on the cohort pairs where both types and the merge were fitted; number at right).

**How to read it.** The dashed line is the noise floor ({100 * X99:.1f}%), the 99th percentile of confusion among pairs that should be distinct ({100 * p[('without one-study pairs', 'p99')]:.1f}% without pairs whose confusion comes from one study; p95 {100 * p[('all assumed distinct', 'p95')]:.2f}%). Black named dots are the floor pairs at or above the line ({outs or 'none'}). Circles are pairs above the floor in two or more studies, diamonds in fewer. The x axis of A is linear below 1% and logarithmic above.

**What it shows.** {words[npass].capitalize() if npass <= 10 else npass} candidate pairs were above the noise floor in two or more studies; pooling them would give {nde} DE types (today 18): {"; ".join(" + ".join(short(t) for t in g) for g in groups) or "none"}.

Source: `fig_noise_floor_family_v5.py`; tables in `..` (written by `../noise_floor_family.py`) and `../../de_reproducibility/merge_vs_members.tsv` (written by `summarize_reproducibility.py`). Colours: `benchmark-post-hoc/manuscript_palette.tsv` (family level in A; class level in B and C, with fallback colours listed in the script for {", ".join(short(t) for t in types if tcol[t][1] == "fallback")}).
"""
    cr = pd.DataFrame(crow, columns=["A", "B", "n", "ra", "rb", "rm"]).dropna()
    gain = cr.rm - cr[["ra", "rb"]].max(axis=1)
    nodata = [f"{a}–{b}" for a, b, n, *_ in crow if not n]
    cap = cap.replace("\n\nSource:", f" In C, DE reproducibility was low for every type (ρ {cr[['ra', 'rb']].min().min():.2f} to "
                      f"{cr[['ra', 'rb']].max().max():.2f}); the merged type differed from the more reproducible of its two types "
                      f"by {gain.min():+.2f} to {gain.max():+.2f}. {' and '.join(nodata)} have no value (fewer than ten donors "
                      f"with ten or more cells in two cohorts).\n\nSource:")
    open(capf, "w").write(cap)
    return out, capf, crow


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    ins = {k: f"{HERE}/{k}" for k in ("assumed_distinct_pairs.tsv", "top5_assumed_distinct.tsv", "candidates.tsv",
                                      "floor.tsv", "de_types.tsv")}
    ad = pd.read_csv(ins["assumed_distinct_pairs.tsv"], sep="\t")
    top5 = pd.read_csv(ins["top5_assumed_distinct.tsv"], sep="\t")
    cand = pd.read_csv(ins["candidates.tsv"], sep="\t")
    ptab = pd.read_csv(ins["floor.tsv"], sep="\t")
    X99 = ptab.query("floor_set == 'all assumed distinct' and statistic == 'p99'").value.item()
    de = pd.read_csv(ins["de_types.tsv"], sep="\t")
    r = de[de.rule.str.startswith("family floor p99")].iloc[0]
    groups = [g.split(" + ") for g in r.groups.split("; ")] if r.groups != "none" else []
    ins["merge_vs_members.tsv"] = f"{DR}/merge_vs_members.tsv"
    mvm = pd.read_csv(ins["merge_vs_members.tsv"], sep="\t")
    png, cap, crow = figure(ad, top5, cand, X99, ptab, groups, int(r.n_de_types), mvm)
    pd.DataFrame(crow, columns=["A", "B", "matched_cohort_pairs", "rho_A", "rho_B", "rho_merged"]).to_csv(
        f"{V5}/panel_c_values.tsv", sep="\t", index=False, float_format="%.4f")
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "reused_code": {nff.__file__: sha(nff.__file__)},
               "data_version": "census 2024-07-01; human; scvi_rf; ref_500; cutoff 0; deployed whole_cortex; "
                               "relabel_2026-11-20 scoring; tables from ../manifest.json",
               "palette_sha256": sha(fs.PALETTE_TSV),
               "inputs_sha256": {p: sha(p) for p in ins.values()},
               "outputs_sha256": {p: sha(p) for p in (png, cap, f"{V5}/panel_c_values.tsv", f"{V5}/fig_noise_floor_family_qa.json")},
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{V5}/manifest.json", "w"), indent=1)
    print(open(cap).read())


if __name__ == "__main__":
    main()
