#!/usr/bin/env python
"""Figure: within-study condition effects on per-sample F1, averaged over all configurations, in the style of
Figure S8. Copied from ../condition_effects_per_study/fig_condition_effects.py; reads the c_* tables of
config_mean_tables.py and the a_*/b_* tables.

A: per-sample macro F1 (mean over configurations) by condition within each study. Brackets give the adjusted p
   of the test on those means and n/N, the configurations significant on their own out of those tested.
B (human), C (mouse): per-cell-type difference in mean F1 (control minus group), as heatmaps.
Also writes caption_numbers.json, report_numbers.json (counts quoted in the README) and manifest_fig.json.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import hashlib, json, os, sys, subprocess, datetime
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402

ORG = {"human": "homo_sapiens", "mouse": "mus_musculus"}
CTRL_COLOR = "#BFBFBF"  # palette grey (Neural stem cell / unlabelled grey)

samples = pd.read_csv(f"{HERE}/c_sample_mean_f1.tsv", sep="\t")
st = pd.read_csv(f"{HERE}/c_study_tests.tsv", sep="\t")
# group order within a study as in Figure S8 (FTLD before ALS, TBI before T4)
st = st.assign(o=st.study.map({s: i for i, s in enumerate(st.study.unique())})).sort_values(["o", "group"], ascending=[True, False]).drop(columns="o")
lb = pd.read_csv(f"{HERE}/c_celltype_means.tsv", sep="\t")


def short(g):
    return {"Major Depressive Disorder (MDD)": "MDD", "Alzheimer disease": "AD", "yes": "AD pathology",
            "Setd1a CRISPR-Cas9": "Setd1a KO", "HDACi - CFC": "HDACi",
            "AppNL-G-F/NL-G-F": "App NL-G-F"}.get(g, g)


# rows for panel A: per study (human then mouse, order of the summary table) control then groups
rows = []
for (org, study), d in st.groupby(["organism", "study"], sort=False):
    # with two groups, control sits between them so each bracket joins adjacent rows (no nesting)
    g = list(d.group)
    rows += [(org, study, x) for x in (["control"] + g if len(g) == 1 else g[:1] + ["control"] + g[1:])]

PAGE = 356  # mm (Figure S8 is 365; 9 mm of empty space between A and B/C removed)
H = PAGE * fs.MM
MMH = lambda mm: mm / PAGE  # figure fraction from mm above the bottom edge
fig = plt.figure(figsize=(fs.FULL_W, H))
axA = fig.add_axes([0.30, MMH(186), 0.66, MMH(154)])
rng = np.random.default_rng(0)
ylab, ypos, y = [], [], 0
pos = {}
prev = None
for org, study, cond in rows:
    if prev is not None and study != prev:
        y += 0.6
    prev = study
    v = samples.loc[(samples.study == study) & (samples.condition == cond), "macro_f1"].values
    col = CTRL_COLOR if cond == "control" else fs.ORGANISM_COLORS[ORG[org]]
    axA.boxplot(v, positions=[y], vert=False, widths=0.6, showfliers=False, patch_artist=True,
                boxprops=dict(facecolor=col, alpha=0.5, linewidth=0.8), medianprops=dict(color="black", linewidth=1),
                whiskerprops=dict(linewidth=0.8), capprops=dict(linewidth=0.8))
    axA.scatter(v, y + rng.uniform(-0.2, 0.2, len(v)), s=4, color=col, edgecolor="black", linewidth=0.2, zorder=3)
    lab = f"{study}  {short(cond)}" if cond == "control" else short(cond)
    ylab.append(lab)
    ypos.append(y)
    pos[(study, cond)] = y
    y += 1
axA.set_yticks(ypos, ylab)
axA.invert_yaxis()
axA.set_xlabel("Per-sample macro F1 (mean over configurations)")
lo = np.floor(samples.macro_f1.min() * 10) / 10
axA.set_xlim(lo, 1.25)
axA.xaxis.label.set_x(((lo + 1) / 2 - lo) / (1.25 - lo))  # centred under the data range
axA.set_xticks(np.round(np.arange(lo, 1.0001, 0.1), 1))
axA.spines["bottom"].set_bounds(lo, 1.0)


def stars(r):
    """BH-adjusted p as stars; "not tested" when either group has < 3 samples."""
    if r.status != "tested":
        return "not tested"
    s = "***" if r.p_adj < 0.001 else "**" if r.p_adj < 0.01 else "*" if r.p_adj < 0.05 else "ns"
    return f"{s}  {r.n_configs_adj_lt_05}/{r.n_configs_tested}"


for study, d in st.groupby("study", sort=False):
    for k, r in enumerate(d.itertuples()):
        y0, y1 = pos[(study, "control")], pos[(study, r.group)]
        x = 1.035
        axA.plot([1.015, x, x, 1.015], [y0, y0, y1, y1], color="black", lw=0.7, clip_on=False)
        axA.text(x + 0.006, (y0 + y1) / 2, stars(r), va="center", ha="left", fontsize=fs.TXT)
from matplotlib.patches import Patch  # noqa: E402
# box-colour legend in the empty left part of panel A, beside the GSE199460.2 / GSE214244.1 rows
ly = np.mean([pos[k] for k in pos if k[0] in ("GSE199460.2", "GSE214244.1")])
axA.legend(handles=[Patch(facecolor=CTRL_COLOR, alpha=0.5, edgecolor="grey", label="Control"),
                    Patch(facecolor=fs.ORGANISM_COLORS["homo_sapiens"], alpha=0.5, edgecolor="grey", label="Human disease"),
                    Patch(facecolor=fs.ORGANISM_COLORS["mus_musculus"], alpha=0.5, edgecolor="grey", label="Mouse perturbation")],
           loc="center left", bbox_to_anchor=(lo, ly), bbox_transform=axA.transData, handlelength=1.2,
           borderaxespad=0, borderpad=0.2)
# bracket key above panel A, right-aligned
fig.text(0.96, MMH(342), "*: BH-adjusted p < 0.05, ns: p ≥ 0.05, not tested: < 3 samples per group\n"
         "n/N: configurations with adjusted p < 0.05 / configurations tested", ha="right", va="bottom",
         fontsize=fs.TXT)

# panels B (human) and C (mouse): mean F1 difference per study x group x cell type
META = f"{WORKSPACE}/annotation-benchmark/meta"
MAPS = {"human": f"{META}/census_map_human.tsv", "mouse": f"{META}/census_map_mouse_author.tsv"}
NOT_TESTED = "#BFBFBF"
GLOBAL_ONLY = "#404040"  # strip colour for labels with no subclass/class/family (e.g. "Neuron")
FAM_ORDER = list(fs.PALETTE["family"]); CLS_ORDER = list(fs.PALETTE["class"])


def lineage(label, cmap):
    """(class, family) of a label from the census map, matching subclass, then class, then family."""
    for lv in ("subclass", "class", "family"):
        r = cmap[cmap[lv] == label]
        if len(r):
            return (r["class"].iloc[0] if lv != "family" else None), r["family"].iloc[0]
    if (cmap["global"] == label).any():  # coarse author labels (e.g. "Neuron") exist only at the global level
        return None, None
    raise KeyError(label)


def label_color(label, cmap):
    cls, fam = lineage(label, cmap)
    for lab, lv in ((label, None), (cls, "class"), (fam, "family")):
        if lab is None:
            continue
        try:
            return fs.color(lab, lv)
        except KeyError:
            pass
    return GLOBAL_ONLY  # no palette entry at any level (global-only label)


def order(labels, cmap):
    def key(l):
        cls, fam = lineage(l, cmap)
        return (FAM_ORDER.index(fam) if fam in FAM_ORDER else -1 if fam is None else 99,
                CLS_ORDER.index(cls) if cls in CLS_ORDER else 99, l)
    return sorted(labels, key=key)


lb["contrast"] = lb.study + " " + lb.group.map(short)
# colour range from tested contrasts; larger descriptive values saturate (colour bar extends)
lim = np.nanmax(np.abs(lb.loc[lb.status != "descriptive", "diff_control_minus_group"]))
norm = TwoSlopeNorm(0, -lim, lim)
cm = plt.get_cmap("RdBu_r").copy(); cm.set_bad(NOT_TESTED)
from matplotlib.colors import to_rgb  # noqa: E402


def heat(org, ax, sax, title):
    """Cell types as rows (palette strip at left), contrasts as columns."""
    d = lb[lb.organism == org]
    cmap = pd.read_csv(MAPS[org], sep="\t")
    cts = order(d.label.unique(), cmap)
    rows = list(dict.fromkeys((st.study + " " + st.group.map(short))[st.organism == org].loc[lambda x: x.isin(d.contrast)]))
    piv = lambda v, f="first": d.pivot_table(index="label", columns="contrast", values=v, aggfunc=f).reindex(index=cts, columns=rows)
    M = piv("diff_control_minus_group")
    D = d.assign(desc=d.status == "descriptive").pivot_table(index="label", columns="contrast", values="desc", aggfunc="any") \
        .reindex(index=cts, columns=rows).eq(True)
    ax.imshow(np.ma.masked_invalid(M.values), cmap=cm, norm=norm, aspect="auto")
    yy, xx = np.nonzero(D.values)
    ax.scatter(xx, yy, s=8, color="black", marker="o", edgecolors="white", linewidths=0.4)
    sax.imshow(np.array([[to_rgb(label_color(c, cmap))] for c in cts]), aspect="auto")
    sax.set_yticks(range(len(cts)), [fs.display(c) for c in cts]); sax.set_xticks([])
    ax.set_yticks([]); ax.set_xticks(range(len(rows)), rows, rotation=90)
    ax.set_title(title, fontsize=fs.TXT, loc="left")
    for a_ in (ax, sax):
        for sp in a_.spines.values():
            sp.set_visible(False)
        a_.tick_params(length=0)
    return len(rows), len(cts)


# B and C side by side; sizes in mm, one row per cell type, one column per contrast
ROW, COL, TOP = 4.2, 4.8, 160  # 4.2 (was 4.4) so the extra human row (deep layer non-IT) fits the page
W = lambda mm: mm / (fs.FULL_W / fs.MM)
nB = (lb[lb.organism == "human"].contrast.nunique(), lb[lb.organism == "human"].label.nunique())
nC = (lb[lb.organism == "mouse"].contrast.nunique(), lb[lb.organism == "mouse"].label.nunique())
xB, xC = 37, 133
axB = fig.add_axes([W(xB), MMH(TOP - ROW * nB[1]), W(COL * nB[0]), MMH(ROW * nB[1])])
sB = fig.add_axes([W(xB - 4), MMH(TOP - ROW * nB[1]), W(3), MMH(ROW * nB[1])])
heat("human", axB, sB, "Human")
axC = fig.add_axes([W(xC), MMH(TOP - ROW * nC[1]), W(COL * nC[0]), MMH(ROW * nC[1])])
sC = fig.add_axes([W(xC - 4), MMH(TOP - ROW * nC[1]), W(3), MMH(ROW * nC[1])])
heat("mouse", axC, sC, "Mouse")
cax = fig.add_axes([W(100), MMH(36), W(75), MMH(2.5)])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cm), cax=cax, orientation="horizontal", extend="both")
cb.set_label("F1 difference (control − group)", fontsize=fs.TXT)
from matplotlib.lines import Line2D  # noqa: E402
fig.legend(handles=[Patch(facecolor=NOT_TESTED, label="Absent, or < 3 samples per group"),
                    Line2D([], [], marker="o", color="black", markeredgecolor="white", linestyle="none", markersize=3.5,
                           label="Descriptive (group < 3 samples)")],
           loc="lower left", bbox_to_anchor=(W(88), MMH(1)), handlelength=1.2, borderaxespad=0)
fs.letter(fig, 0.05, H - 0.05, "A")
fs.letter(fig, 0.05, (TOP + 12) * fs.MM, "B")
fs.letter(fig, W(85) * fs.FULL_W, (TOP + 12) * fs.MM, "C")
T = st[st.status == "tested"]
sigT = T[T.p_adj < 0.05]
caption_numbers = dict(n_configs=st.groupby("organism").n_configs.first().to_dict(), n_study_tests=len(T),
    n_study_significant=len(sigT), studies=T[["study", "group", "n_control", "n_group", "diff_control_minus_group", "p", "p_adj",
                                             "n_configs_adj_lt_05", "n_configs_tested"]].to_dict("records"),
    n_celltype_differences=lb.groupby(["organism", "status"]).size().unstack(fill_value=0).to_dict("index"),
    max_abs_celltype_difference=float(lim),
    largest_celltype_difference=lb[lb.status != "descriptive"].sort_values("diff_control_minus_group", key=abs, ascending=False)
        .head(3)[["study", "group", "label", "n_control", "n_group", "diff_control_minus_group", "n_configs"]].to_dict("records"),
    median_celltype_difference=lb.groupby(["study", "group"], sort=False).diff_control_minus_group.median().rename(lambda x: x, level=0)
        .reset_index().to_dict("records"))
json.dump(caption_numbers, open(f"{HERE}/caption_numbers.json", "w"), indent=1)

out = f"{HERE}/condition_effects_all_configs.png"
qa = fs.save(fig, out, title_axes=[axA])

# counts quoted in the README, unchanged from the previous version of this script
a, b, bl = (pd.read_csv(f"{HERE}/{f}", sep="\t") for f in ("a_study_tests.tsv", "b_study_tests.tsv", "b_celltype_tests.tsv.gz"))
a, b = a[a.status == "tested"], b[b.status == "tested"]
K = ["method", "reference", "subsample_ref", "cutoff"]; hum = b[b.organism == "human"]; cmc = b[b.study == "CMC"]; sig = cmc[cmc.p_adj < .05]
c0 = cmc[cmc.cutoff == 0]; agg = cmc[cmc.reference == "whole cortex"]
rng_of = lambda d: [d.diff_control_minus_group.min(), d.diff_control_minus_group.max()]
anysig = lambda d: int(d[d.p_adj < .05].groupby(K).ngroups)
L0 = bl[(bl.cutoff == 0) & (bl.p_adj < .05)]
num = dict(human_configs=int(hum.groupby(K).ngroups), human_configs_any_study_sig=anysig(hum),
    human_configs_cutoff0=int(c0.shape[0]), human_configs_cutoff0_any_study_sig=anysig(hum[hum.cutoff == 0]),
    non_cmc_sig_tests=int((b[b.study != "CMC"].p_adj < .05).sum()),
    cmc=dict(n_sig=len(sig), n_configs=len(cmc), n_raw_sig=int((cmc.p < .05).sum()), n_lower_in_cases=int((cmc.diff_control_minus_group > 0).sum()),
        n_sig_lower_in_cases=int((sig.diff_control_minus_group > 0).sum()), diff_range=rng_of(cmc),
        by_method={m: [int((d.p_adj < .05).sum()), len(d)] for m, d in cmc.groupby("method")},
        cutoff0_by_method={m: [int((d.p_adj < .05).sum()), len(d)] for m, d in c0.groupby("method")},
        cutoff0_diff_range=rng_of(c0), aggregated_by_method={m: [int((d.p_adj < .05).sum()), len(d), *rng_of(d)] for m, d in agg.groupby("method")}),
    celltype_sig_cutoff0=L0[K + ["study", "group", "label", "p_adj"]].to_dict("records"),
    # sensitivity: human tests as their own family for the aggregated reference
    cmc_a_human_only_family={})
from statsmodels.stats.multitest import multipletests
for m, d in a[a.organism == "human"].groupby("method"):
    num["cmc_a_human_only_family"][m] = float(multipletests(d.p, method="fdr_bh")[1][(d.study == "CMC").values][0])
json.dump(num, open(f"{HERE}/report_numbers.json", "w"), indent=1)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "HEAD"], text=True).strip()
me = os.path.abspath(__file__)
ins = [f"{HERE}/{f}" for f in ("manifest.json", "c_sample_mean_f1.tsv", "c_study_tests.tsv", "c_celltype_means.tsv", "a_study_tests.tsv",
                               "b_study_tests.tsv", "b_celltype_tests.tsv.gz")] + list(MAPS.values()) + [fs.PALETTE_TSV]
upstream = json.load(open(f"{HERE}/manifest.json"))
json.dump(dict(scripts={p: sha(p) for p in (me, f"{HERE}/config_mean_tables.py", fs.__file__)}, git_commit=commit,
               note="scripts not committed at run time", copied_from=f"{os.path.dirname(HERE)}/condition_effects_per_study/fig_condition_effects.py",
               data_version=upstream["data_version"], run_at=datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
               source_tables=upstream["inputs"], inputs={p: sha(p) for p in ins},
               outputs={p: sha(p) for p in (out, f"{HERE}/caption_numbers.json", f"{HERE}/report_numbers.json")}, layout_qa=qa),
          open(f"{HERE}/manifest_fig.json", "w"), indent=1)
print(qa)
