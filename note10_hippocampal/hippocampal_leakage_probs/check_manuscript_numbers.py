#!/usr/bin/env python3
"""Check that every mouse number changed in sc-manuscript for the split-taxonomy switch (2026-10-29) is reproduced,
at the printed precision, from the source files of evaluation_summary.nf 2024-07-01/mus_musculus_split_taxonomy (full
run, not _matched), the Figure 3 Spearman table and the reference_coverage rerun (reference_coverage/mouse_split_taxonomy),
and that each printed string is present in manuscript.md or supplement.md. Prints one line per number; exits 1 on a miss.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import MANUSCRIPT_DIR, REPO_ROOT, WORKSPACE  # noqa: E402  (config/paths.env)
import glob
import sys

import pandas as pd

ES = f"{WORKSPACE}/evaluation_summary.nf"
RUN = f"{ES}/2024-07-01/mus_musculus_split_taxonomy/100/dataset_id/SCT/gap_false"
MOD = glob.glob(f"{RUN}/aggregated_models/*/files")[0]
COV = f"{REPO_ROOT}/note06_references/reference_coverage/mouse_split_taxonomy"
MS = MANUSCRIPT_DIR
TEXT = open(f"{MS}/manuscript.md").read() + open(f"{MS}/supplement.md").read()
rd = lambda p: pd.read_csv(p, sep="\t")
f3 = lambda x: f"{x:.3f}"
f2 = lambda x: f"{x:.2f}".replace("-", "−")
pct0 = lambda x: f"{x:.0f}%"
checks = []  # (label, printed string expected in text, value from source)


def add(label, printed, value):
    checks.append((label, printed, value))


m = rd(f"{MOD}/method_emmeans_summary.tsv").set_index(["key", "method"])
for meth in ["scvi_knn", "seurat", "scvi_rf"]:
    r = m.loc[("subclass", meth)]
    for s, v in (("emm", r.response), ("lcl", r["asymp.LCL"]), ("ucl", r["asymp.UCL"])):
        add(f"subclass {meth} {s}", f3(v), f3(v))
fam = m.loc["family"].response
add("family min", f3(fam.min()), f3(fam.min()))
add("family max", f3(fam.max()), f3(fam.max()))
c = rd(f"{MOD}/method_emmeans_estimates.tsv").set_index(["key", "contrast"])["p.value"]
add("p seurat/knn subclass", "p = 0.24", f"p = {c[('subclass', 'seurat / scvi_knn')]:.2f}")
add("p seurat/knn family", "p = 0.39", f"p = {c[('family', 'seurat / scvi_knn')]:.2f}")
add("p seurat/rf subclass", "p = 0.014", f"p = {c[('subclass', 'seurat / scvi_rf')]:.3f}")
add("p rf/knn subclass < 0.001", "p < 0.001", "p < 0.001" if c[("subclass", "scvi_rf / scvi_knn")] < 0.001 else "FAIL")
ce = rd(f"{MOD}/method_cutoff_effects.tsv")
ce = ce[ce.key == "subclass"].assign(cutoff=lambda d: d.cutoff.astype(float)).set_index(["method", "cutoff"]).fit
for meth in ["scvi_rf", "scvi_knn", "seurat"]:
    v = ce[(meth, 0.0)] - ce[(meth, 0.75)]
    add(f"cutoff drop {meth}", f3(v), f3(v))
rm = rd(f"{MOD}/reference_method_emmeans_summary.tsv")
tenx = rm[(rm.key == "subclass") & rm.reference.str.endswith("regions 10x")].set_index("method")
lo, hi = tenx.response.idxmin(), tenx.response.idxmax()
add("10x min", f"{f3(tenx.response.min())} to {f3(tenx.response.max())}", f"{f3(tenx.response.min())} to {f3(tenx.response.max())}")
for meth in (lo, hi):
    s = f"{f3(tenx.loc[meth, 'asymp.LCL'])} to {f3(tenx.loc[meth, 'asymp.UCL'])}"
    add(f"10x CI {meth}", s, s)
sub = rm[rm.key == "subclass"]
best = sub.loc[sub.groupby("reference").response.idxmax(), ["reference", "method"]]
seurat_best = sorted("10x" if "10x" in r else "motor" if "motor cortex" in r else r for r in best[best.method == "seurat"].reference)
add("Seurat best on 10x and MOp", "Seurat had the highest estimate on this reference and on the motor cortex atlas",
    "Seurat had the highest estimate on this reference and on the motor cortex atlas"
    if seurat_best == ["10x", "motor"] else f"FAIL {seurat_best}")
mc = rd(f"{MOD}/model_coefs.tsv")
sd = mc[(mc.key == "subclass") & (mc.effect == "ran_pars")].estimate.iloc[0]
add("study SD", f"{sd:.3f} in mouse", f"{sd:.3f} in mouse")
for fn, col, levels in (("subsample_ref_emmeans_summary.tsv", "subsample_ref", ["500", "100"]),
                        ("treatment_emmeans_summary.tsv", "treatment_state", ["no treatment", "treatment"])):
    d = rd(f"{MOD}/{fn}")
    d = d[d.key == "subclass"].astype({col: str}).set_index(col)
    a, b = (d.loc[x] for x in levels)
    s = (f"{f3(a.response)}, 95% CI {f3(a['asymp.LCL'])} to {f3(a['asymp.UCL'])}, vs. "
         f"{f3(b.response)}, {f3(b['asymp.LCL'])} to {f3(b['asymp.UCL'])}")
    add(fn, s, s)
lr = pd.read_csv(f"{RUN}/aggregated_results/files/label_results.tsv.gz", sep="\t",
                 usecols=["label", "precision", "recall", "key", "cutoff", "method"])
lr = lr[(lr.key == "subclass") & (lr.cutoff == 0)]
mac = lr[lr.label == "Macrophage"].groupby("method")[["precision", "recall"]].mean()
s = f"precision {f3(mac.precision.min())} to {f3(mac.precision.max())} and recall {f2(mac.recall.min())} to {f2(mac.recall.max())}"
add("macrophage", s, s)
sp = rd(f"{ES}/combined_orgs/split_taxonomy/f1_vs_support_spearman.tsv")
k = sp[(sp.organism == "Mouse") & (sp.method == "scvi_knn")].set_index("predictor")
s = (f"{f2(k.loc['support', 'rho_points'])} across {k.loc['support', 'n_points']} pairs and "
     f"{f2(k.loc['support', 'rho_medians'])} across {k.loc['support', 'n_celltypes']} cell types in mouse")
add("F1 vs support", s, s)
s = f"{f2(k.loc['ref_support', 'rho_points'])} in mouse across pairs"
add("F1 vs ref support", s, s)
sr = pd.read_csv(f"{RUN}/aggregated_results/files/sample_results.tsv.gz", sep="\t", usecols=["study", "query"])
s = f"seven mouse query experiments ({sr['query'].nunique()} samples)"
add("n samples", s, s if sr.study.nunique() == 7 else "FAIL")
cov = rd(f"{COV}/coverage.tsv")
cov = cov[(cov.key == "subclass") & (cov.organism == "mus_musculus")]
allc = cov[cov.study == "ALL"].frac_missing.max()
add("coverage all", f"{100 * allc:.1f}% of query cells, up to {100 * cov.frac_missing[cov.reference != 'AITAEAOMPMCCT'].max():.1f}%",
    f"{100 * allc:.1f}% of query cells, up to {100 * cov.frac_missing[cov.reference != 'AITAEAOMPMCCT'].max():.1f}%")
add("coverage main text", f"made up {100 * allc:.0f}% of mouse query cells", f"made up {100 * allc:.0f}% of mouse query cells")
con = rd(f"{COV}/contamination_by_predicted_label.tsv")
it = con[(con.reference == "AITAEAOMPMCCT") & (con.cutoff == 0) & (con.predicted_label == "L2/3-6 IT")].pct_absent
s = f"{round(it.min())}% to {round(it.max())}% of L2/3-6 IT calls"
add("MOp IT contamination", s, s)

bad = 0
for label, printed, value in checks:
    ok = printed == value and printed in TEXT
    bad += not ok
    print(("OK  " if ok else "MISS"), label, "|", printed, "| source:", value)
sys.exit(1 if bad else 0)
