"""Figure: (A) bulk pH signature vs recorded pH; (B) case coefficient on macro F1 under each adjustment (88-sample set)."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, statsmodels.api as sm
HERE = Path(__file__).resolve().parent
plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})
V = pd.read_csv(HERE/"per_sample_signature.tsv", sep="\t")
M = pd.read_csv(HERE/"linear_models_signature.tsv", sep="\t").query("samples == 'complete_pH_PMI_88'")
fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 6), gridspec_kw={"width_ratios": [1, 1.35]})
z = V.dropna(subset=["pH"])
for c, col, lab in ((0, "#7f7f7f", "control"), (1, "#d95f02", "schizophrenia")):
    d = z[z.case == c]; a.scatter(d.pH, d.ph_lowph_all, s=40, color=col, alpha=.8, label=f"{lab} (n = {len(d)})", edgecolor="none")
f = sm.OLS(z.ph_lowph_all, sm.add_constant(z.pH)).fit(); xs = np.linspace(z.pH.min(), z.pH.max(), 50)
p = f.get_prediction(sm.add_constant(xs)).summary_frame(); a.plot(xs, p["mean"], "k-"); a.fill_between(xs, p.mean_ci_lower, p.mean_ci_upper, color="k", alpha=.12)
a.set_xlabel("Recorded brain pH"); a.set_ylabel("pH signature, all cells\n(SD; > 0 = low-pH pattern)"); a.legend(frameon=False, fontsize=11, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, scatterpoints=1, handletextpad=0.1, columnspacing=0.8)
a.text(-0.2, 1.06, "A", transform=a.transAxes, fontsize=16, fontweight="bold")
MODS = [("unadjusted", "unadjusted"), ("PMI", "PMI"), ("ph_lowph_all", "pH sig."), ("PMI+ph_lowph_all", "PMI + pH sig."),
        ("agonal_slow_all", "agonal sig."), ("agonal_slow_glia", "agonal sig., glia*"), ("PMI+agonal_slow_glia", "PMI + agonal sig., glia*")]
OUT = [("scvi_rf", "scVI RF", "#1b9e77"), ("scvi_knn", "scVI kNN", "#7570b3"), ("seurat", "Seurat", "#e7298a"), ("all_config_mean", "all-config. mean", "#333333")]
for j, (m, lab, col) in enumerate(OUT):
    for i, (k, _) in enumerate(MODS):
        r = M[(M.method == m) & (M.model == k)].iloc[0]; y = i + (j-1.5)*0.18
        b.errorbar(r.case_coef, y, xerr=[[r.case_coef-r.ci_lo], [r.ci_hi-r.case_coef]], fmt="o", color=col, ms=6, capsize=0, label=lab if i == 0 else None)
b.axvline(0, color="k", lw=.8); b.set_yticks(range(len(MODS))); b.set_yticklabels([t for _, t in MODS]); b.invert_yaxis()
b.set_xlabel("Case minus control macro F1 (95% CI)"); b.legend(frameon=False, fontsize=11, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4, handletextpad=0.2, columnspacing=0.8)
b.text(-0.45, 1.06, "B", transform=b.transAxes, fontsize=16, fontweight="bold")
fig.tight_layout(); fig.savefig(HERE/"cmc_case_f1_ph_genes.png", dpi=200)
