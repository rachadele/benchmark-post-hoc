#!/usr/bin/env python3
"""Whole-family merge test, human and mouse (Rachel, 2026-12-11: "test all the families please").

Copied from ../class_groups/class_groups.py; groups are family_cell_type of the pipeline rename tables
(sc-annotation-pipeline-rachel-dev/assets) instead of class_cell_type. Human benchmark types map to families through
../noise_floor_family/type_family.tsv; mouse types through the census author map joined to the mouse rename table
(as merge_rule_mouse.families()). Members: types of the family with author cells in the deployed setting.

Deployed setting only: whole cortex reference, scVI RF, 500 reference cells per type, cutoff 0. Reads cached count
tables only (../counts_scvi_rf_500.tsv.gz, ../../merge_rule_mouse/counts_mouse_scvi_rf_500.tsv.gz).

For a family G and member m:
  confusion into the rest = proportion of author m cells called any other member of G, per sample; mean per study;
    mean across studies.
  studies above floor = studies whose confusion exceeds the noise floor (human 0.0467, mouse 0.0964).
  own F1 and family-merged F1 per sample, then per study, then across studies (f1_gain_ci.per_sample_f1); paired
    difference merged - own in samples with author m cells; 95% interval from 2000 resamples (studies, then samples
    within studies; seed 1), as ../f1_gain_ci/f1_gain_ci.py.
No verdicts are written. The family table lists the members above the floor in 2 or more studies (not drawn).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I family_groups.py
     (--figure-only redraws the figure and caption from the cached TSVs)
"""
import datetime as dt
import hashlib
import importlib.util
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MR = os.path.dirname(HERE)
BPH = os.path.dirname(os.path.dirname(MR))
sys.path.insert(0, BPH)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.transforms as mt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

_spec = importlib.util.spec_from_file_location("fgc", f"{MR}/f1_gain_ci/f1_gain_ci.py")
fgc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fgc)

ASSETS = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev/assets"
CMAP_MM = "/space/grp/rschwartz/rschwartz/annotation-benchmark/meta/census_map_mouse_author.tsv"
FIG_DIR = f"{MR}/figure"
FIG, CAP, FIG_QA = f"{FIG_DIR}/merge_rule_families.png", f"{FIG_DIR}/merge_rule_families.md", f"{HERE}/figure_qa.json"
MEM_TSV, FAM_TSV = f"{HERE}/family_members.tsv", f"{HERE}/family_summary.tsv"
DEPLOYED, MIN_STUDIES = "whole_cortex", 2
COL_X = (1.33, 1.67)  # right edges of the Studies and Cells columns, in panel B axes fractions
SETS = {
    "human": dict(counts=f"{MR}/counts_scvi_rf_500.tsv.gz", rename=f"{ASSETS}/rename_cells_homo_sapiens.tsv",
                  typemap=f"{MR}/noise_floor_family/type_family.tsv", floor_tsv=f"{MR}/noise_floor_family/floor.tsv"),
    "mouse": dict(counts=f"{BPH}/results_de_merge_level/merge_rule_mouse/counts_mouse_scvi_rf_500.tsv.gz",
                  rename=f"{ASSETS}/rename_cells_mus_musculus.tsv", typemap=CMAP_MM,
                  floor_tsv=f"{BPH}/results_de_merge_level/merge_rule_mouse/threshold.tsv"),
}
F1_CHECK = f"{MR}/f1_gain_ci/f1_gain_ci.tsv"
SHORT = {"Endothelial": "Endo", "Pericyte": "PC", "Chandelier": "Chand", "Cajal-Retzius cell": "CR"}
SIDE = {"CNS macrophage": "CNS\nmacrophage", "Glutamatergic": "Glutama-\ntergic"}
# family label -> palette key (family level of manuscript_palette.tsv), as merge_rule_human.png
FAMPAL = {"glutamatergic neuron": "Glutamatergic", "GABAergic interneuron": "GABAergic",
          "brain vascular cell": "Vascular", "immune": "Immune", "central nervous system macrophage": "CNS macrophage",
          "astrocyte": "Astrocyte", "oligodendrocyte": "Oligodendrocyte", "oligodendrocyte precursor cell": "OPC",
          "microglial cell": "Microglia", "neural stem cell": "Neural stem cell"}
ORDER = ["glutamatergic neuron", "GABAergic interneuron", "brain vascular cell", "immune",
         "central nervous system macrophage"]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def short(t):
    return SHORT.get(t, t)


def fname(k):
    return FAMPAL.get(k, k)


def floor(org, p):
    t = pd.read_csv(p, sep="\t")
    if org == "human":
        return float(t[(t.floor_set == "all assumed distinct") & (t.statistic == "p99")].value.item())
    return float(t.X.item())


def family_of(org, cfg):
    """benchmark type -> family_cell_type of the rename table."""
    rn = pd.read_csv(cfg["rename"], sep="\t")
    if org == "human":
        tm = pd.read_csv(cfg["typemap"], sep="\t")
        fam = rn.drop_duplicates("subclass_cell_type").set_index("subclass_cell_type").family_cell_type
        return {r.benchmark_type: fam[r.subclass_cell_type] for r in tm.itertuples()}
    cm = pd.read_csv(cfg["typemap"], sep="\t")[["author_cell_type", "subclass"]]
    j = cm.merge(rn[["author_cell_type", "family_cell_type"]], on="author_cell_type").drop_duplicates(
        ["subclass", "family_cell_type"])
    assert not j.subclass.duplicated().any(), "subclass maps to more than one family"
    return dict(zip(j.subclass, j.family_cell_type))


def confusion(c, m, others, studies):
    """per-study mean of the per-sample proportion of author m cells called any of `others`."""
    d = c[c.author_subclass == m]
    s = d.assign(hit=d.n * d.predicted_subclass.isin(others)).groupby(["study", "query"])[["hit", "n"]].sum()
    s = s[s.n > 0]
    per = (s.hit / s.n).groupby(level="study").mean()
    return per.reindex(studies)


def evaluate(c, group, X, samples, st, studies):
    fm = fgc.per_sample_f1(c, group, samples).to_numpy()
    f1_merged = fgc.hier_mean(fm, st)
    rows = []
    for m in group:
        per = confusion(c, m, [o for o in group if o != m], studies)
        fo = fgc.per_sample_f1(c, (m,), samples).to_numpy()
        d = fm - fo
        lo, hi = fgc.boot(d, st, np.random.default_rng(fgc.SEED), True)
        rows.append(dict(member=m, f1_own=fgc.hier_mean(fo, st), confusion_into_rest=per.mean(),
                         n_studies=int(per.notna().sum()), n_samples=int((~np.isnan(d)).sum()),
                         studies_above_floor=int((per > X).sum()),
                         per_study_confusion="; ".join(f"{k}={v:.3f}" for k, v in per.dropna().items()),
                         f1_merged=f1_merged, diff_merged_minus_own=fgc.hier_mean(d, st), ci_lo=lo, ci_hi=hi))
    return pd.DataFrame(rows)


def run(org, cfg):
    X = floor(org, cfg["floor_tsv"])
    c = pd.read_csv(cfg["counts"], sep="\t", dtype={"n": int})
    c = c[(c.reference == DEPLOYED) & (c.n > 0)]
    samples = pd.MultiIndex.from_frame(c[["study", "query"]].drop_duplicates().sort_values(["study", "query"]))
    st = samples.get_level_values("study").to_numpy()
    studies = sorted(np.unique(st))
    author_types = set(c.author_subclass)
    fams = {}
    for t, k in family_of(org, cfg).items():
        fams.setdefault(k, []).append(t)
    members, summary = [], []
    for k, ts in fams.items():
        with_cells = [t for t in ts if t in author_types]
        base = dict(organism=org, family_cell_type=k, n_types=len(ts), n_members=len(with_cells),
                    members=" + ".join(with_cells), no_author_cells=" + ".join(t for t in ts if t not in author_types))
        if len(ts) < 2:
            summary.append(dict(base, tested=False, note="one type in the family"))
            continue
        if len(with_cells) < 2:
            summary.append(dict(base, tested=False, note=f"{len(with_cells)} type(s) with author cells"))
            continue
        t = evaluate(c, tuple(with_cells), X, samples, st, studies)
        members.append(t.assign(organism=org, family_cell_type=k, floor=X))
        above = t[t.studies_above_floor >= MIN_STUDIES].member
        f_all = fgc.hier_mean(fgc.per_sample_f1(c, tuple(ts), samples).to_numpy(), st)
        summary.append(dict(base, tested=True, note="", f1_merged=t.f1_merged.iloc[0], f1_merged_all_types=f_all,
                            members_above_floor_2plus_studies=", ".join(above) or "none"))
    return X, pd.concat(members), pd.DataFrame(summary), len(samples), len(studies)


def support(org):
    """studies and total author cells per member, deployed whole_cortex reference only (one count per cell)."""
    c = pd.read_csv(SETS[org]["counts"], sep="\t", dtype={"n": int})
    c = c[(c.reference == DEPLOYED) & (c.n > 0)]
    return c.groupby("author_subclass").agg(n_cells=("n", "sum"), n_studies_cells=("study", "nunique"))


def check_human_class(mem):
    """members' own F1 must match ../class_groups/class_members.tsv (same types, same samples)."""
    ref = pd.read_csv(f"{MR}/class_groups/class_members.tsv", sep="\t")
    j = mem.merge(ref[["organism", "member", "f1_own"]], on=["organism", "member"], suffixes=("", "_class"))
    dev = float((j.f1_own - j.f1_own_class).abs().max())
    assert dev < 1e-3, dev
    return dev, len(j)


def order_blocks(fam):
    t = fam[fam.tested].copy()
    t["o"] = [ORDER.index(k) if k in ORDER else 99 for k in t.family_cell_type]
    t["org"] = (t.organism == "mouse").astype(int)
    return [(r.organism, r.family_cell_type) for r in t.sort_values(["org", "o"]).itertuples()]


def figure(mem, fam, floors):
    m = mem
    blocks, rows = [], []
    y = 0
    for o, k in order_blocks(fam)[::-1]:  # bottom to top
        d = m[(m.organism == o) & (m.family_cell_type == k)].sort_values("f1_own", ascending=False)  # lowest on top
        lo = y
        for r in d.itertuples():
            rows.append((y, r))
            y += 1
        blocks.append((o, k, lo, y - 1))
        y += 0.6
    H = 0.95 + 0.30 * y
    fig = plt.figure(figsize=(fs.FULL_W, H))
    left, gap, wA, wB = 0.30, 0.04, 0.22, 0.24
    bot = 1.3 / H
    axA = fig.add_axes([left, bot, wA, 1 - bot - 0.45 / H])
    axB = fig.add_axes([left + wA + gap, bot, wB, 1 - bot - 0.45 / H], sharey=axA)
    ylim = (-0.7, y - 0.6 + 0.1)
    for r_y, r in rows:
        col = fs.color(fname(r.family_cell_type), "family")
        per = [float(v.split("=")[1]) for v in str(r.per_study_confusion).split("; ") if "=" in v]
        axA.scatter([100 * p for p in per], [r_y] * len(per), s=10, color="#9a9a9a", zorder=2, lw=0)
        axA.scatter(100 * r.confusion_into_rest, r_y, s=42, zorder=4, color=col, edgecolor=col, lw=1.4)
        axB.scatter(r.f1_own, r_y, s=42, zorder=4, color=col, edgecolor=col, lw=1.4)
        axB.text(COL_X[0], r_y, f"{r.n_studies_cells}", transform=axB.get_yaxis_transform(), ha="right",
                 va="center", color="#333333")
        axB.text(COL_X[1], r_y, f"{r.n_cells:,}", transform=axB.get_yaxis_transform(), ha="right", va="center",
                 color="#333333")
        axB.scatter(r.f1_merged, r_y, s=120, marker="|", color="black", lw=2.2, zorder=5)
        left_of = r.f1_own < r.f1_merged
        axB.annotate(f"{r.f1_own:.2f}", (r.f1_own, r_y), xytext=(-8 if left_of else 8, 0),
                     textcoords="offset points", ha="right" if left_of else "left", va="center", color="#333333")
    for o, k, lo, hi in blocks:  # merged F1 once per family, on the top row (lowest own F1)
        r_y, r = max([(r_y, r) for r_y, r in rows if lo <= r_y <= hi], key=lambda t: t[0])
        right = r.f1_own < r.f1_merged  # own label sits left of the bar, so merged label goes right
        axB.annotate(f"{r.f1_merged:.2f}", (r.f1_merged, r_y), xytext=(8 if right else -8, 0),
                     textcoords="offset points", ha="left" if right else "right", va="center", color="black",
                     fontweight="bold")
        axA.plot([100 * floors[o]] * 2, [lo - 0.45, hi + 0.45], ls="--", color="#555555", lw=1, zorder=3)
    axA.set_yticks([r_y for r_y, _ in rows])
    axA.set_yticklabels([short(r.member) for _, r in rows])
    axA.set_ylim(*ylim)
    axA.set_xlim(-2, 102)
    axA.set_xlabel("Cells called another\nfamily member (%)")
    axB.set_xlabel("F1")
    axB.set_xlim(-0.3, 1.05)  # room for own-F1 labels left of dots near 0
    axB.spines["bottom"].set_bounds(0, 1.05)
    axB.spines["left"].set_visible(False)
    axB.tick_params(axis="y", length=0)
    axB.set_xticks([0, 0.5, 1.0])
    plt.setp(axB.get_yticklabels(), visible=False)
    for a in (axA, axB):
        a.grid(axis="x", color="#eeeeee", lw=0.6, zorder=0)
    fig.canvas.draw()
    rr = fig.canvas.get_renderer()
    tick_x0 = min(t.get_window_extent(rr).x0 for t in axA.get_yticklabels()) / fig.bbox.width
    sx = tick_x0 - 0.018
    btr = mt.blended_transform_factory(fig.transFigure, axA.transData)
    for o, k, lo, hi in blocks:
        fig.patches.append(plt.Rectangle((sx, lo - 0.42), 0.008, hi - lo + 0.84, transform=btr,
                                         color=fs.color(fname(k), "family"), clip_on=False))
        fig.text(sx - 0.008, (lo + hi) / 2, f"{o.capitalize()}\n{SIDE.get(fname(k), fname(k))}", transform=btr, ha="right",
                 va="center", color="#333333")
    fs.letter(fig, 0.05, H - 0.05, "A")
    fs.letter(fig, (left + wA + gap - 0.04) * fs.FULL_W, H - 0.05, "B")
    for x, lab in zip(COL_X, ("Studies", "Cells")):
        axB.text(x, ylim[1] + 0.15, lab, transform=axB.get_yaxis_transform(), ha="right", va="bottom",
                 fontweight="bold", color="#333333")
    hA = [Line2D([], [], marker="o", ls="", color="#555555", ms=7, label="Mean across studies"),
          Line2D([], [], marker="o", ls="", color="#9a9a9a", ms=4, label="One study's value"),
          Line2D([], [], ls="--", color="#555555", label="Noise floor"),
          Line2D([], [], marker="|", ls="", color="black", ms=11, mew=2.2, label="F1 of one label for the family")]
    fig.legend(handles=hA, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0), handletextpad=0.3,
               columnspacing=1.0)
    return fs.save(fig, FIG, qa_json=FIG_QA)


def caption(mem, fam, floors):
    parts = []
    for o, k in order_blocks(fam):
        d = mem[(mem.organism == o) & (mem.family_cell_type == k)].sort_values("f1_own")
        ms = ", ".join(f"{r.member} {100 * r.confusion_into_rest:.0f}% (F1 {r.f1_own:.2f}, merged minus own "
                       f"{r.diff_merged_minus_own:+.2f})" for r in d.itertuples())
        parts.append(f"{o} {fname(k)}, merged F1 {d.f1_merged.iloc[0]:.2f}: {ms}")
    txt = f"""# merge_rule_families.png

![](merge_rule_families.png)

**What it is.** One row per cell type with author cells, grouped by its family in the pipeline rename table (family_cell_type, named beside the coloured sidebar; human above mouse), showing in panel A the proportion of the type's author cells that the deployed classifier (whole cortex reference, scVI RF, 500 cells per type, cutoff 0) called another member of its family and in panel B the type's own F1 and the F1 of one merged label for the family, each computed per sample, then per study, then across studies.

**How to read it.** In panel A grey dots are single studies, the coloured dot is the mean across studies and the dashed line is the noise floor (human {100 * floors['human']:.1f}%, mouse {100 * floors['mouse']:.1f}%); in panel B the coloured dot and plain number are the own F1, the black bar and bold number (once per family) are the merged F1, rows within a family run from lowest own F1 at the top, and the Studies and Cells columns give the studies with author cells of the type and their total author cells under the whole cortex reference.

**What it shows.** Across studies, the proportion called another family member, own F1 and the paired change (merged minus own) were: {"; ".join(parts)}.

Source: `benchmark-post-hoc/results_de_merge_level/merge_rule/family_groups/family_groups.py`; values, bootstrap intervals and untested families in `family_members.tsv` and `family_summary.tsv` in that folder.
"""
    open(CAP, "w").write(txt)


def load_cached():
    mem = pd.read_csv(MEM_TSV, sep="\t")
    fam = pd.read_csv(FAM_TSV, sep="\t")
    mem["per_study_confusion"] = mem.per_study_confusion.fillna("")
    return mem, fam, mem.groupby("organism").floor.first().to_dict()


def write_manifest(started, meta, check, qa):
    outs = [MEM_TSV, FAM_TSV, FIG, CAP, FIG_QA]
    inputs = [p for cfg in SETS.values() for p in (cfg["counts"], cfg["rename"], cfg["typemap"], cfg["floor_tsv"])]
    man = dict(script=__file__, script_sha256=sha(__file__), started=started,
               finished=dt.datetime.now().astimezone().isoformat(timespec="seconds"),
               data_version="census 2024-07-01; scvi_rf; ref_500; cutoff 0; deployed whole_cortex",
               n_boot=fgc.NBOOT, seed=fgc.SEED, summary=meta, check_own_f1_vs_class_groups=check, figure_qa=qa,
               inputs={p: sha(p) for p in inputs + [f"{MR}/class_groups/class_members.tsv", fgc.__file__]},
               outputs={p: sha(p) for p in outs})
    json.dump(man, open(f"{HERE}/manifest.json", "w"), indent=1)
    with open(f"{HERE}/MANIFEST.sha256", "w") as f:
        for p in outs + [__file__, f"{HERE}/README.md"]:
            if os.path.exists(p):
                f.write(f"{sha(p)}  {os.path.relpath(p, HERE)}\n")


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    if "--figure-only" in sys.argv:
        mem, fam, floors = load_cached()
        man = json.load(open(f"{HERE}/manifest.json"))
        qa = figure(mem, fam, floors)
        caption(mem, fam, floors)
        write_manifest(man["started"], man["summary"], man["check_own_f1_vs_class_groups"], qa)
        print(json.dumps(qa, indent=1))
        return
    floors, M, F, meta = {}, [], [], {}
    for org, cfg in SETS.items():
        X, mem, fam, ns, nst = run(org, cfg)
        floors[org] = X
        M.append(mem), F.append(fam)
        meta[org] = dict(floor=X, n_samples_deployed=ns, n_studies_deployed=nst)
    mem, fam = pd.concat(M), pd.concat(F)
    dev, n = check_human_class(mem)
    cols = ["organism", "family_cell_type", "member", "n_studies", "n_samples", "f1_own", "confusion_into_rest",
            "studies_above_floor", "floor", "f1_merged", "diff_merged_minus_own", "ci_lo", "ci_hi",
            "per_study_confusion"]
    sup = pd.concat([support(o).assign(organism=o) for o in SETS]).reset_index().rename(
        columns={"author_subclass": "member"})
    mem = mem[cols].merge(sup, on=["organism", "member"], how="left")
    mem.to_csv(MEM_TSV, sep="\t", index=False, float_format="%.4f")
    fam.to_csv(FAM_TSV, sep="\t", index=False, float_format="%.4f")
    qa = figure(mem, fam, floors)
    caption(mem, fam, floors)
    write_manifest(started, meta, dict(max_abs_diff=dev, n_members=n), qa)
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 120):
        print(mem.drop(columns="per_study_confusion").round(3).to_string(index=False))
        print(fam.to_string(index=False))
    print(json.dumps(dict(meta, own_f1_check=(dev, n)), indent=1))


if __name__ == "__main__":
    main()
