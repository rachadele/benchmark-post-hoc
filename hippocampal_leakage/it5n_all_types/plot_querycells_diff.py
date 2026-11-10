"""Median it5n effect (it5n minus baseline per-sample F1) with 100 vs 500 query cells per sample.
Reads compare_querycells.tsv (compare_querycells.py); writes querycells_100_vs_500.png and its manifest."""
import hashlib, json, sys
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

src = HERE / "compare_querycells.tsv"
d = pd.read_csv(src, sep="\t")
STUDY = {"GSE124952": "PFC", "GSE185454": "Hipp."}
NAME = {"scvi_knn": "kNN", "scvi_rf": "RF", "seurat": "Seurat"}
MARK = {50: "s", 100: "o", 500: "^"}
plt.rcParams.update({"font.size": 12})
fig, ax = plt.subplots(figsize=(7.5, 7))
for (m, n), g in d.groupby(["method", "N"]):
    ax.scatter(g.median_diff_q100, g.median_diff_q500, c=fs.METHOD_COLORS[m], marker=MARK.get(n, "o"),
               s=60, alpha=0.8, edgecolor="white", linewidth=0.5)
lo = min(d.median_diff_q100.min(), d.median_diff_q500.min()) - 0.05
hi = max(d.median_diff_q100.max(), d.median_diff_q500.max()) + 0.05
ax.plot([lo, hi], [lo, hi], color="grey", lw=1, ls="--", zorder=0)
ax.axhline(0, color="grey", lw=0.5, zorder=0); ax.axvline(0, color="grey", lw=0.5, zorder=0)
lab = d[(d.change_in_median_diff.abs() >= 0.05) | (d.median_diff_q100.abs() >= 0.2)]
lab = lab[~((lab.cell_type == "OPC"))]  # OPC rows sit at 0 vs -0.05/-0.06; left unlabelled to avoid overlap
OFF = {("seurat", "CA3", 100): (-10, 14), ("scvi_rf", "CA3", 500): (10, -14), ("scvi_rf", "DG", 100): (10, 0),
       ("scvi_rf", "DG", 500): (10, -4), ("scvi_knn", "Cortical glutamatergic", 100): (-10, -22),
       ("scvi_knn", "Cortical glutamatergic", 500): (-10, -22)}
for _, r in lab.iterrows():
    dx, dy = OFF.get((r.method, r.cell_type, r.N), (8, -4))
    ax.annotate(f"{NAME[r.method]} {r.cell_type.replace('Cortical glutamatergic', 'cort. glut.')}\n({STUDY[r.study]}, N={r.N})",
                (r.median_diff_q100, r.median_diff_q500), xytext=(dx, dy), textcoords="offset points", fontsize=10,
                ha="right" if dx < 0 else "left", va="center")
ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
ax.set_xlabel("F1 change, it5n − baseline\n100 query cells per sample", fontsize=13)
ax.set_ylabel("F1 change, it5n − baseline\n500 query cells per sample", fontsize=13)
h = [plt.Line2D([], [], ls="", marker="o", color=fs.METHOD_COLORS[m], label=NAME[m]) for m in NAME]
h += [plt.Line2D([], [], ls="", marker=MARK[n], color="grey", label=f"{n} ref. cells per type") for n in sorted(d.N.unique())]
ax.legend(handles=h, fontsize=11, frameon=False, loc="upper left")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
out = HERE / "querycells_100_vs_500.png"
fig.savefig(out, dpi=300)
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
json.dump({"output": str(out), "inputs": {str(src): sha(src)}, "script_sha256": sha(__file__),
           "data_version": "it5n_query_cells_2026-11-10 vs fine_type_pilot_2026-11-09",
           "created": datetime.now(timezone.utc).isoformat(), "n_points": len(d),
           "labelled_abs_change_ge": 0.05}, open(HERE / "manifest_querycells_100_vs_500.json", "w"), indent=1)
print(lab[["N", "method", "study", "cell_type", "median_diff_q100", "median_diff_q500"]].to_string(index=False))
