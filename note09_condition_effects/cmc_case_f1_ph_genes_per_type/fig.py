"""Figure: (A) per-unit signature vs recorded pH (Spearman rho); (B) % of the case macro F1 gap removed by each per-unit
signature (88-sample set); (C) glia reconciliation: -log10 p of the agonal signature term on scVI RF and kNN macro F1."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent
plt.rcParams.update({"font.size": 14, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})
T = pd.read_csv(HERE/"signature_tests_per_type.tsv", sep="\t")
M = pd.read_csv(HERE/"linear_models_per_type.tsv", sep="\t").query("model == 'sig'")
R = pd.read_csv(HERE/"glia_reconciliation.tsv", sep="\t").query("axis == 'agonal_slow' and method in ['scvi_rf', 'scvi_knn']")
ref = pd.read_csv(HERE.parent.parent/"note09_condition_effects/cmc_case_f1_ph_genes/signature_tests.tsv", sep="\t").set_index("signature")
merged = {"sparse GABAergic", "sparse non-neuron", "class deep layer non-IT"}
order = T.query("axis == 'ph_lowph'").sort_values("rho_pH").unit.tolist(); yi = {c: i for i, c in enumerate(order)}
lab = lambda c: (c.replace("L2.3", "L2/3").replace("L5.6", "L5/6").replace("_", " ").replace("class deep layer non-IT", "deep non-IT (+L5 ET)")
                 + (" †" if c in merged else ""))
fig, (a, b, c) = plt.subplots(1, 3, figsize=(22, 9.5), gridspec_kw=dict(width_ratios=[1, 1, 1.05]))
AX = [("ph_lowph", "pH signature", "#d95f02", "o"), ("agonal_slow", "agonal signature", "#1b9e77", "s")]
for k, (ax_, name, col, mk) in enumerate(AX):
    d = T[T.axis == ax_]; y = d.unit.map(yi) + (k-.5)*.25
    a.scatter(d.rho_pH, y, color=col, marker=mk, s=60, label=name)
    for _, r in d[d.p_pH < .05].iterrows(): a.text(r.rho_pH, yi[r.unit]+(k-.5)*.25, "  *", va="center", fontsize=14, color=col)
    a.axvline(ref.loc[f"{ax_}_all", "rho_pH"], color=col, ls="--", lw=1.2)
for ax in (a, b):
    ax.axvline(0, color="k", lw=.8); ax.set_yticks(range(len(order))); ax.set_yticklabels([lab(u) for u in order])
b.set_yticklabels([])
a.set_xlabel("Spearman ρ, signature vs recorded pH"); a.legend(frameon=False, fontsize=12, loc="lower center", bbox_to_anchor=(.5, 1.0), ncol=2)
OUT = [("scvi_rf", "scVI RF", "#1b9e77"), ("scvi_knn", "scVI kNN", "#7570b3"), ("seurat", "Seurat", "#e7298a"), ("all_config_mean", "all-config. mean", "#333333")]
for j, (m, name, col) in enumerate(OUT):
    for k, (ax_, _, _, mk) in enumerate(AX):
        d = M[(M.method == m) & (M.axis == ax_)]; y = d.unit.map(yi) + (j-1.5)*.17
        b.scatter(d.pct_gap_removed, y, color=col, marker=mk, s=40, facecolors=col if k == 0 else "none", label=name if k == 0 else None)
b.set_xlabel("% of case macro F1 gap removed\nby the per-unit signature")
b.legend(frameon=False, fontsize=12, loc="lower center", bbox_to_anchor=(.5, 1.0), ncol=2, handletextpad=.1, columnspacing=.6)
units = ["glia (prior composite)", "glia without Astro", "glia without Oligo", "glia without OPC", "glia without Micro",
         "Astro", "Oligo", "OPC", "sparse non-neuron", "Micro alone (below threshold)"]
models = [("sig", "signature", "o"), ("PMI+sig", "+ PMI", "s"), ("PMI+sig+neuron_prop", "+ PMI + neuron prop.", "D")]
yc = {u: i for i, u in enumerate(units[::-1])}
for j, (m, name, col) in enumerate(OUT[:2]):
    for k, (mod, mname, mk) in enumerate(models):
        d = R[(R.method == m) & (R.model == mod)]; y = d.unit.map(yc) + (j*3+k-2.5)*.12
        c.scatter(-np.log10(d.sig_p), y, color=col, marker=mk, s=45, facecolors=col if k != 1 else "none",
                  label=f"{name}, {mname}")
c.axvline(-np.log10(.05), color="k", ls=":", lw=1); c.set_yticks(range(len(units)))
c.set_yticklabels([u.replace(" (below threshold)", " ‡").replace(" (prior composite)", " (prior)") for u in units[::-1]])
c.set_xlabel("−log10 p, agonal signature term\n(macro F1, 88-sample set)")
c.legend(frameon=False, fontsize=11, loc="lower center", bbox_to_anchor=(.45, 1.0), ncol=2, handletextpad=.1, columnspacing=.5)
for x, l in ((.005, "A"), (.36, "B"), (.66, "C")): fig.text(x, .97, l, fontsize=18, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, .95)); fig.savefig(HERE/"cmc_case_f1_ph_genes_per_type.png", dpi=150)
