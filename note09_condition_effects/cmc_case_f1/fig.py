"""Figure cmc_case_f1.png, report_numbers.json and manifest.json; reads only the tables of analyze.py."""
import datetime, hashlib, json, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; sys.dont_write_bytecode = True; sys.path.insert(0, str(HERE.parent.parent))
import figstyle as fs
import matplotlib.pyplot as plt
R = lambda f: pd.read_csv(HERE/f, sep="\t")
ME = ["scvi_rf", "scvi_knn", "seurat"]; S, O, D, L1, L2 = map(R, ["per_sample_metrics.tsv", "overall_metrics.tsv", "gap_decomposition.tsv", "linear_models.tsv", "linear_models_depth.tsv"])
fig = plt.figure(figsize=(fs.FULL_W, 250*fs.MM)); rng = np.random.default_rng(0)
def ax(x, y, w, h): return fig.add_axes([x, y/250, w, h/250])
for i, (v, t) in enumerate([("macro_f1", "Macro F1, all types"), ("macro_f1_support_ge5", "Macro F1, types\nwith ≥ 5 cells"), ("accuracy", "Accuracy")]):
    a = ax(.10+.31*i, 163, .24, 66); a.set_title(t, fontsize=12)
    for j, m in enumerate(ME):
        for k, col in ((0, "#BFBFBF"), (1, fs.METHOD_COLORS[m])):
            y = S[(S.method == m) & (S.case == k)][v].dropna(); x = j+(-.2 if k == 0 else .2)
            a.boxplot(y, positions=[x], widths=.34, showfliers=False, patch_artist=True, boxprops=dict(facecolor=col, alpha=.45, lw=.8), medianprops=dict(color="k", lw=1.4), whiskerprops=dict(lw=.8), capprops=dict(lw=.8))
            a.scatter(x+rng.uniform(-.12, .12, len(y)), y, s=4, color=col if k else "#737373", lw=0, zorder=3)
        a.text(j, 1.035, f"{O[(O.method == m) & (O.variable == v)]['diff'].iloc[0]:.3f}", ha="center")
    a.set_ylim(.4, 1.08); a.set_yticks([.4, .6, .8, 1]); a.set_xticks(range(3), ["RF", "kNN", "Seurat"]); a.set_xlim(-.55, 2.55)
    if i == 0: a.set_ylabel("Per-sample value")
b = ax(.21, 20, .28, 118); o = D.groupby("label").within_type.mean().sort_values(); 
for j, m in enumerate(ME): b.scatter(1000*D[D.method == m].set_index("label").within_type.reindex(o.index), np.arange(len(o)), s=22, color=fs.METHOD_COLORS[m], label=fs.METHOD_NAMES[m], zorder=3)
b.axvline(0, color="k", lw=.8); b.set_yticks(range(len(o)), o.index); b.set_ylim(-.7, len(o)-.3); b.grid(axis="y", lw=.3); b.set_xlabel("Contribution to macro\nF1 gap (× 0.001)")
f = ax(.70, 20, .27, 118)
sets = [("Unadjusted", L2, "unadjusted"), ("Depth", L2, "depth"), ("PMI", L1, "PMI"), ("Depth, PMI", L2, "depth+PMI"), ("Depth, mito,\ndonor", L2, "depth+donor"), ("+ composition", L2, "all_within_type_depth")]
for i, (n, t, k) in enumerate(sets):
    for j, m in enumerate(ME):
        r = t[(t.method == m) & (t.outcome == "macro_f1") & (t.samples == "complete_cases") & (t.model == k)].iloc[0]; y = -i+.22*(1-j)
        f.plot([-r.ci_hi, -r.ci_lo], [y, y], color=fs.METHOD_COLORS[m], lw=1.4); f.scatter(-r.case_coef, y, s=24, color=fs.METHOD_COLORS[m], zorder=3)
f.axvline(0, color="k", lw=.8); f.set_yticks([-i for i in range(6)], [s[0] for s in sets]); f.set_xlabel("Control minus case\nmacro F1 (95% CI)")
h, l = b.get_legend_handles_labels(); fig.legend(h, l, ncol=3, loc="upper center", bbox_to_anchor=(.55, 156/250), handletextpad=.2)
for x, y, s in ((1, 248, "A"), (1, 145, "B"), (97, 145, "C")): fs.letter(fig, x*fs.MM, y*fs.MM, s)
print(fs.save(fig, HERE/"cmc_case_f1.png", HERE/"fig_layout_qa.json"))
# numbers quoted in README/REPORT
dg = D.groupby("method")[["within_type", "presence", "total"]].sum(); num = {}
for m in ME:
    u = lambda t, k, y="macro_f1": float(t[(t.method == m) & (t.outcome == y) & (t.samples == "complete_cases") & (t.model == k)].case_coef.iloc[0])
    b0 = u(L2, "unadjusted"); num[m] = dict(within_type_pct=100*dg.within_type[m]/dg.total[m], presence_pct=100*dg.presence[m]/dg.total[m],
        **{f"pct_gap_removed_{n}": 100*(1-u(t, k)/b0) for n, t, k in (("depth", L2, "depth"), ("PMI", L1, "PMI"), ("depth_PMI", L2, "depth+PMI"), ("depth_donor", L2, "depth+donor"), ("all", L2, "all_within_type_depth"))})
json.dump(num, open(HERE/"report_numbers.json", "w"), indent=1); print(json.dumps(num, indent=1))
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as g:
        for c in iter(lambda: g.read(1 << 20), b""): h.update(c)
    return h.hexdigest()
W = Path("/space/grp/rschwartz/rschwartz"); inp = {**json.load(open(HERE/"inputs_cells.json")), **json.load(open(HERE/"inputs_sample.json"))}
for p in ["get_gemma_data.nf/all_homo_sapiens_samples/cell_type_assignments/CMC.celltypes.tsv", "annotation-benchmark/meta/relabel_homo_sapiens/CMC_relabel.tsv", "psychENCODE-reanalysis/gemma/metadata/CMC_sample_meta.tsv", "benchmark-post-hoc/manuscript_palette.tsv", "benchmark-post-hoc/figstyle.py"]: inp[str(W/p)] = sha(W/p)
mt = {p: datetime.datetime.fromtimestamp(Path(p).stat().st_mtime).astimezone().isoformat(timespec="seconds") for p in inp if Path(p).exists()}
json.dump(dict(command=str(HERE/"run.sh"), data_version="census 2024-07-01; homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20; predictions relabel-author-markers-2026-11-20/merged_input; aggregated reference (whole cortex), 500 per type, cutoff 0, subclass",
    git_commit=subprocess.check_output(["git", "-C", str(HERE), "rev-parse", "HEAD"], text=True).strip(), note="scripts not committed", timestamp=datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    seed=42, inputs_sha256=inp, inputs_mtime=mt, outputs_sha256={str(p): sha(p) for p in sorted(HERE.iterdir()) if p.is_file() and p.name not in ("manifest.json", "run.log", "README.md")}), open(HERE/"manifest.json", "w"), indent=1)
