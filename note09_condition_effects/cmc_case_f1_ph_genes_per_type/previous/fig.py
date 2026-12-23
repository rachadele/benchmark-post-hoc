"""Figure: (A) per-type signature vs recorded pH (Spearman rho); (B) % of the case macro F1 gap removed by each per-type signature (88-sample set)."""
from pathlib import Path
import pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent
plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})
T = pd.read_csv(HERE/"signature_tests_per_type.tsv", sep="\t")
M = pd.read_csv(HERE/"linear_models_per_type.tsv", sep="\t").query("model == 'sig'")
ref = pd.read_csv(HERE.parent/"cmc_case_f1_ph_genes/signature_tests.tsv", sep="\t").set_index("signature")
order = T.query("axis == 'ph_lowph'").sort_values("rho_pH").cell_type.tolist(); yi = {c: i for i, c in enumerate(order)}
lab = lambda c: c.replace("L2.3", "L2/3").replace("L5.6", "L5/6").replace("_", " ")
fig, (a, b) = plt.subplots(1, 2, figsize=(14, 8.5), sharey=True)
AX = [("ph_lowph", "pH signature", "#d95f02", "o"), ("agonal_slow", "agonal signature", "#1b9e77", "s")]
for k, (ax_, name, col, mk) in enumerate(AX):
    d = T[T.axis == ax_]; y = d.cell_type.map(yi) + (k-.5)*.25
    a.scatter(d.rho_pH, y, color=col, marker=mk, s=60, label=name)
    for _, r in d[d.p_pH < .05].iterrows(): a.text(r.rho_pH, yi[r.cell_type]+(k-.5)*.25, "  *", va="center", fontsize=13, color=col)
    a.axvline(ref.loc[f"{ax_}_all", "rho_pH"], color=col, ls="--", lw=1.2)
a.axvline(0, color="k", lw=.8); a.set_yticks(range(len(order))); a.set_yticklabels([lab(c) for c in order])
a.set_xlabel("Spearman ρ, signature vs recorded pH"); a.legend(frameon=False, fontsize=11, loc="lower center", bbox_to_anchor=(.5, 1.0), ncol=2)
fig.text(.01, .97, "A", fontsize=16, fontweight="bold")
OUT = [("scvi_rf", "scVI RF", "#1b9e77"), ("scvi_knn", "scVI kNN", "#7570b3"), ("seurat", "Seurat", "#e7298a"), ("all_config_mean", "all-config. mean", "#333333")]
for j, (m, name, col) in enumerate(OUT):
    for k, (ax_, _, _, mk) in enumerate(AX):
        d = M[(M.method == m) & (M.axis == ax_)]; y = d.cell_type.map(yi) + (j-1.5)*.17
        b.scatter(d.pct_gap_removed, y, color=col, marker=mk, s=40, facecolors=col if k == 0 else "none", label=name if k == 0 else None)
b.axvline(0, color="k", lw=.8); b.set_xlabel("% of case macro F1 gap removed\nby the per-type signature")
b.legend(frameon=False, fontsize=11, loc="lower center", bbox_to_anchor=(.5, 1.0), ncol=4, handletextpad=.1, columnspacing=.6)
fig.text(.53, .97, "B", fontsize=16, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, .96)); fig.savefig(HERE/"cmc_case_f1_ph_genes_per_type.png", dpi=200)
