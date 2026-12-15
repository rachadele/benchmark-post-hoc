"""Compare published Figure 2 GLMM tables (subclass key) with the refits in fits/.
Writes, per organism: fixed_effects_<org>.tsv (logit-scale estimate, Wald 95% CI, p, stars)
and contrasts_<org>.tsv (Figure 2D covariate contrasts and Figure 2E within-reference method
contrasts; odds ratios with 95% CI from the delta method, emmeans p as plotted), plus
star_changes.tsv and tables.md. Stars follow plot_combined_figures.R sig_stars().
Usage: python -I compare.py"""
import os, glob, json, numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ESN = "/space/grp/rschwartz/rschwartz/evaluation_summary.nf/2024-07-01"
PUB = {"human": glob.glob(f"{ESN}/homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20/100/dataset_id/SCT/"
                          "gap_false/aggregated_models/macro_f1_*/files")[0],
       "mouse": glob.glob(f"{ESN}/mus_musculus_split_taxonomy/100/dataset_id/SCT/gap_false/"
                          "aggregated_models/macro_f1_*/files")[0]}
FITS = {"human": ["H0", "H1", "H2"], "mouse": ["M0", "M1"]}
KEY = "subclass"
FACTORS = ["disease_state", "sex", "region_match", "treatment", "subsample_ref"]


def stars(p):
    return np.select([p < 0.001, p < 0.01, p < 0.05], ["***", "**", "*"], "ns")


def fixed(d):
    t = pd.read_csv(f"{d}/model_coefs.tsv", sep="\t")
    t = t[(t.key == KEY) & (t.effect == "fixed")]
    return pd.DataFrame({"term": t.term, "est": t.estimate, "lo": t.estimate - 1.96 * t["std.error"],
                         "hi": t.estimate + 1.96 * t["std.error"], "p": t["p.value"]})


def contrasts(d):
    out = []
    for fct in FACTORS:
        f = f"{d}/{fct}_emmeans_estimates.tsv"
        if os.path.exists(f):
            t = pd.read_csv(f, sep="\t"); t = t[t.key == KEY]
            out.append(t.assign(panel="2D", factor=fct))
    t = pd.read_csv(f"{d}/reference_method_emmeans_estimates.tsv", sep="\t"); t = t[t.key == KEY]
    ref = t.contrast.str.extract(r"^\((.+) (seurat|scvi_rf|scvi_knn)\) / \((.+) (seurat|scvi_rf|scvi_knn)\)$")
    ref2 = t.contrast.str.extract(r"^(.+) (seurat|scvi_rf|scvi_knn) / (.+) (seurat|scvi_rf|scvi_knn)$")
    ref = ref.fillna(ref2)
    t = t[(ref[0] == ref[2]) & ref[0].notna()]
    out.append(t.assign(panel="2E", factor="reference:method"))
    t = pd.concat(out)
    r = t["ratio"] if "ratio" in t else t["odds.ratio"]
    se_log = t.SE / r
    return pd.DataFrame({"panel": t.panel, "factor": t["factor"], "term": t.contrast, "est": r,
                         "lo": np.exp(np.log(r) - 1.96 * se_log), "hi": np.exp(np.log(r) + 1.96 * se_log),
                         "p": t["p.value"]})


def wide(org, fn):
    cols = {"published": fn(PUB[org])}
    for f in FITS[org]:
        d = f"{HERE}/fits/{f}/files"
        if os.path.exists(f"{d}/model_coefs.tsv"):
            cols[f] = fn(d)
    idx = [c for c in cols["published"].columns if c in ("panel", "factor", "term")]
    m = None
    for name, t in cols.items():
        t = t.copy(); t["stars"] = stars(t.p.values)
        t = t.rename(columns={c: f"{c}_{name}" for c in ("est", "lo", "hi", "p", "stars")})
        m = t if m is None else m.merge(t, on=idx, how="outer")
    sc = [c for c in m.columns if c.startswith("stars_")]
    m["star_change"] = m[sc].nunique(axis=1, dropna=False) > 1
    return m


def fmt(m, names, org):
    lines = [f"| term | " + " | ".join(f"{n} est [95% CI] p" for n in names) + " |",
             "|---" * (len(names) + 1) + "|"]
    for _, r in m.iterrows():
        cells = []
        for n in names:
            if f"est_{n}" not in r or pd.isna(r[f"est_{n}"]):
                cells.append("NA"); continue
            cells.append(f"{r[f'est_{n}']:.3f} [{r[f'lo_{n}']:.3f}, {r[f'hi_{n}']:.3f}] {r[f'p_{n}']:.2g} {r[f'stars_{n}']}")
        flag = " **(star change)**" if r.star_change else ""
        lines.append(f"| {r.term}{flag} | " + " | ".join(cells) + " |")
    return lines


md, changes = ["# GLMM refit tables (subclass key)", "",
               "Fixed effects on the logit scale (Wald 95% CI); contrasts as odds ratios (delta-method 95% CI). "
               "Stars as in Figure 2: *** p<0.001, ** p<0.01, * p<0.05, ns.", ""], []
for org in ("human", "mouse"):
    names = ["published"] + [f for f in FITS[org] if os.path.exists(f"{HERE}/fits/{f}/files/model_coefs.tsv")]
    fe, ct = wide(org, fixed), wide(org, contrasts)
    fe.to_csv(f"{HERE}/fixed_effects_{org}.tsv", sep="\t", index=False)
    ct.to_csv(f"{HERE}/contrasts_{org}.tsv", sep="\t", index=False)
    for kind, m in (("fixed", fe), ("contrast", ct)):
        c = m[m.star_change].copy(); c.insert(0, "organism", org); c.insert(1, "kind", kind)
        changes.append(c)
    md += [f"## {org}: fixed effects", ""] + fmt(fe, names, org) + ["", f"## {org}: Figure 2D/2E contrasts", ""] \
        + fmt(ct, names, org) + [""]
pd.concat(changes).to_csv(f"{HERE}/star_changes.tsv", sep="\t", index=False)
open(f"{HERE}/tables.md", "w").write("\n".join(md) + "\n")
print(pd.concat(changes)[["organism", "kind", "term"] + [c for c in pd.concat(changes).columns if c.startswith("stars_")]].to_string())
