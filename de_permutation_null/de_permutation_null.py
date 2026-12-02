#!/usr/bin/env python
"""Chance-level null for the DE agreement correlations of sc-manuscript (DE section, Supplementary Note 8).

Run: PYTHONNOUSERSITE=1 $CONDA_ENVS/scanpyenv/bin/python de_permutation_null.py
Tests (both from psychENCODE-reanalysis/results_v2.1.2_limma, limma-voom, QC-masked pseudobulks):
  published  Emani et al. 2024 published DEGs vs our DE, Spearman rho of our moderated t (lfc/lfcSE) vs the published
             signed Wald statistic (lfc/lfcSE), four contrasts; arms author_labels, pipeline subclass, pipeline class.
             Reproduces psychENCODE-author-de-comparison/bin/compare_de_results.py (72 pairs per arm).
  labels     author-label DE vs pipeline-label DE at subclass, Spearman rho of log2FC, eight contrasts, author types
             matched through assets/author_to_pipeline_map.subclass.json. Reproduces aggregate_pairwise.py
             (comparison/subclass/average_corr/combined/combined_filtered_corr.tsv, 216 pairs).
Observed statistic: mean rho over matched cell type x contrast pairs (one rho per pair, no pooling or weighting).
Nulls:
  mismatched_celltype  within each contrast, permute which second-analysis table each first-analysis cell type is
                       paired with (independently per contrast), then take the mean over all pairs. Also reports the
                       distribution of rho over all mismatched pairs (second table differs from the matched one).
  gene_shuffle         within each matched pair, permute gene labels of the second table, then take the mean over pairs.
Empirical p = (1 + #{null mean >= observed mean}) / (1 + n_perm). Seed 42.
Outputs: pairs.tsv, null_summary.tsv, null_means.tsv.gz, manifest.json.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import datetime, hashlib, json, os, re, sys
import numpy as np
import pandas as pd
from scipy.stats import rankdata

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = WORKSPACE
REA = f"{ROOT}/psychENCODE-reanalysis"
# PSY_R / PSY_PADE / PSY_PIPE_TAG / PSY_NULL_OUT override the v2.1.2 defaults (ten-cohort v2.2.0 run, 2026-12)
R = os.environ.get("PSY_R", f"{REA}/results_v2.1.2_limma")
PADE = os.environ.get("PSY_PADE", f"{ROOT}/psychENCODE-reanalysis/author_de_comparison/results_v2.1.2_limma")
TAG = os.environ.get("PSY_PIPE_TAG", "v2.1.2")
OUTD = os.environ.get("PSY_NULL_OUT", HERE)
DEGS = f"{REA}/source_data/DEGs"
SEED, N_PERM_CT, N_PERM_GENE, MIN_GENES = 42, 10000, 1000, 10

PUB_CONTRASTS = {"ASD": "Disorder_ASD_vs_Control", "Bipolar": "Disorder_Bipolar.Disorder_vs_Control",
                 "Schizophrenia": "Disorder_Schizophrenia_vs_Control", "Aging": "Age_death"}
LABEL_CONTRASTS = ["Age_death", "Biological_Sex_male_vs_female", "Disorder_ASD_vs_Control",
                   "Disorder_Bipolar.Disorder_vs_Control", "Disorder_MDD_vs_Control", "Disorder_PTSD_vs_Control",
                   "Disorder_Schizophrenia_vs_Control", "Disorder_Williams.Syndrome_vs_Control"]
CHECK = {  # (test, arm) -> source table, column, used to assert the reproduced matched rho
    ("published", "author_labels"): f"{PADE}/limma_voom_author_labels/de_comparison_summary.tsv",
    ("published", "pipeline_subclass"): f"{PADE}/limma_voom_pipeline_{TAG}_subclass/de_comparison_summary.tsv",
    ("published", "pipeline_class"): f"{PADE}/limma_voom_pipeline_{TAG}_class/de_comparison_summary.tsv",
    ("labels", "subclass"): f"{R}/comparison/subclass/average_corr/combined/combined_filtered_corr.tsv",
}
INPUTS = set()


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def norm_ct(s):
    return re.sub(r"[._]", "", str(s)).lower()


def read_our(path):
    INPUTS.add(os.path.realpath(path))
    return pd.read_csv(path, sep="\t")


def spearman_ranks(a, b):
    """Rank vectors of the complete pairs of a and b (average ranks, as scipy/pandas Spearman)."""
    ok = ~(np.isnan(a) | np.isnan(b))
    return rankdata(a[ok]), rankdata(b[ok])


def pearson(x, y):
    x = x - x.mean(); y = y - y.mean()
    return float((x * y).sum() / np.sqrt((x * x).sum() * (y * y).sum()))


# ---------- published DEGs vs our DE ----------
def published_tables(arm):
    """{contrast: ({pub_ct: wald Series}, {target_path: wald Series}, {pub_ct: target_path})}."""
    our_dir = {"author_labels": f"{R}/author_submitted_true/subclass/limma_voom/gemma",
               "pipeline_subclass": f"{PADE}/limma_voom_pipeline_{TAG}_subclass/our_results_linked",
               "pipeline_class": f"{PADE}/limma_voom_pipeline_{TAG}_class/our_results_linked"}[arm]
    idx = {norm_ct(d): d for d in os.listdir(our_dir) if os.path.isdir(os.path.join(our_dir, d))}
    out = {}
    for pc, oc in PUB_CONTRASTS.items():
        csv = f"{DEGS}/{pc}_DEGcombined.csv"
        INPUTS.add(csv)
        adf = pd.read_csv(csv, index_col=0)
        pub, ours, match = {}, {}, {}
        for ct, sub in adf.groupby("cell_type"):
            d = idx.get(norm_ct(ct))
            if d is None:
                continue
            p = os.path.join(our_dir, d, oc, f"{oc}_{d}_results.tsv")
            if not os.path.exists(p):
                continue
            a = sub[["gene", "log2FoldChange", "lfcSE"]].dropna(subset=["gene"]).drop_duplicates("gene").set_index("gene")
            pub[ct] = (a["log2FoldChange"] / a["lfcSE"]).replace([np.inf, -np.inf], np.nan)
            target = os.path.realpath(p)
            if target not in ours:
                o = read_our(p)[["gene", "log2FoldChange", "lfcSE"]].dropna(subset=["gene"]).drop_duplicates("gene").set_index("gene")
                ours[target] = (o["log2FoldChange"] / o["lfcSE"]).replace([np.inf, -np.inf], np.nan)
            match[ct] = target
        out[pc] = (pub, ours, match)
    return out


def pair_published(a, b):
    m = pd.concat([a.rename("a"), b.rename("b")], axis=1, join="inner")
    return spearman_ranks(m["a"].to_numpy(float), m["b"].to_numpy(float))


# ---------- author-label vs pipeline-label DE ----------
def label_tables():
    amap = json.load(open(f"{REA}/assets/author_to_pipeline_map.subclass.json"))
    INPUTS.add(f"{REA}/assets/author_to_pipeline_map.subclass.json")
    adir = f"{R}/author_submitted_true/subclass/limma_voom/gemma"
    pdir = f"{R}/author_submitted_false/subclass/limma_voom/gemma"
    out = {}
    for c in LABEL_CONTRASTS:
        auth, pipe, match = {}, {}, {}
        for a_ct, p_ct in amap.items():
            ap = f"{adir}/{a_ct}/{c}/{c}_{a_ct}_results.tsv"
            pp = f"{pdir}/{p_ct}/{c}/{c}_{p_ct}_results.tsv"
            if not (os.path.exists(ap) and os.path.exists(pp)):
                continue
            auth[a_ct] = read_our(ap)[["gene", "log2FoldChange"]]
            if p_ct not in pipe:
                pipe[p_ct] = read_our(pp)[["gene", "log2FoldChange"]]
            match[a_ct] = p_ct
        out[c] = (auth, pipe, match)
    return out


def pair_labels(a, b):
    m = pd.merge(a, b, on="gene", suffixes=("_author", "_gemma"), how="inner")  # as aggregate_pairwise.py
    return spearman_ranks(m["log2FoldChange_author"].to_numpy(float), m["log2FoldChange_gemma"].to_numpy(float))


# ---------- nulls ----------
def run_test(test, arm, tables, pair_fn, rng):
    rows, mats, ranks = [], [], []
    for contrast, (first, second, match) in tables.items():
        cts = sorted(match)
        targets = sorted(set(match.values()))
        M = np.full((len(cts), len(targets)), np.nan)
        for i, ct in enumerate(cts):
            for j, t in enumerate(targets):
                ra, rb = pair_fn(first[ct], second[t])
                if len(ra) < MIN_GENES:
                    continue
                M[i, j] = pearson(ra, rb)
                matched = t == match[ct]
                rows.append(dict(test=test, arm=arm, contrast=contrast, celltype=ct,
                                 compared_to=os.path.basename(os.path.dirname(os.path.dirname(t))) if os.sep in t else t,
                                 matched=matched, n_genes=len(ra), rho=M[i, j]))
                if matched:
                    ranks.append((ra, rb))
        tgt_idx = np.array([targets.index(match[ct]) for ct in cts])
        mats.append((M, tgt_idx))
    pairs = pd.DataFrame(rows)
    obs_vals = np.concatenate([M[np.arange(len(t)), t] for M, t in mats])
    assert not np.isnan(obs_vals).any()
    observed = obs_vals.mean()

    # mismatched cell type: permute pairing within contrast
    ct_null = np.empty(N_PERM_CT)
    for k in range(N_PERM_CT):
        vals = np.concatenate([M[np.arange(len(t)), rng.permutation(t)] for M, t in mats])
        ct_null[k] = np.nanmean(vals)

    # gene shuffle: permute genes of the second table within each matched pair
    g_null = np.empty(N_PERM_GENE)
    for k in range(N_PERM_GENE):
        g_null[k] = np.mean([pearson(ra, rng.permutation(rb)) for ra, rb in ranks])

    mis = pairs.loc[~pairs["matched"], "rho"]
    base = dict(test=test, arm=arm, n_pairs=len(obs_vals), observed_mean=observed, observed_sd=obs_vals.std(ddof=1))
    summ = [dict(base, null="mismatched_celltype", n_perm=N_PERM_CT, null_mean=ct_null.mean(), null_sd=ct_null.std(ddof=1),
                 empirical_p=(1 + (ct_null >= observed).sum()) / (1 + N_PERM_CT),
                 n_mismatched_pairs=len(mis), mismatched_pair_mean=mis.mean(), mismatched_pair_sd=mis.std(ddof=1),
                 frac_mismatched_pairs_ge_observed=(mis >= observed).mean()),
            dict(base, null="gene_shuffle", n_perm=N_PERM_GENE, null_mean=g_null.mean(), null_sd=g_null.std(ddof=1),
                 empirical_p=(1 + (g_null >= observed).sum()) / (1 + N_PERM_GENE))]
    nulls = pd.concat([pd.DataFrame(dict(test=test, arm=arm, null="mismatched_celltype", perm=np.arange(N_PERM_CT), mean_rho=ct_null)),
                       pd.DataFrame(dict(test=test, arm=arm, null="gene_shuffle", perm=np.arange(N_PERM_GENE), mean_rho=g_null))])
    sys.stderr.write(f"[{test}/{arm}] observed {observed:.3f} over {len(obs_vals)} pairs; "
                     f"ct null {ct_null.mean():.3f}+-{ct_null.std(ddof=1):.3f}; gene null {g_null.mean():.4f}\n")
    return pairs, summ, nulls


def check(test, arm, pairs):
    """Assert the matched rho equals the value in the source table."""
    src = CHECK[(test, arm)]
    INPUTS.add(src)
    t = pd.read_csv(src, sep="\t")
    m = pairs[pairs["matched"]]
    if test == "published":
        ref = t.set_index(["author_contrast", "author_cell_type"])["spearman_signed_wald"]
        got = m.set_index(["contrast", "celltype"])["rho"]
    else:
        ref = t.set_index(["contrast", "ct_author"])["spearman_log2FoldChange"]
        got = m.set_index(["contrast", "celltype"])["rho"]
    j = pd.concat([got.rename("got"), ref.rename("ref")], axis=1, join="inner")
    assert len(j) == len(m) == len(ref), (test, arm, len(j), len(m), len(ref))
    assert np.allclose(j["got"], j["ref"], atol=1e-8), (test, arm, (j["got"] - j["ref"]).abs().max())


def main():
    rng = np.random.default_rng(SEED)
    started = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
    all_pairs, all_summ, all_nulls = [], [], []
    for arm in ["author_labels", "pipeline_subclass", "pipeline_class"]:
        p, s, n = run_test("published", arm, published_tables(arm), pair_published, rng)
        check("published", arm, p)
        all_pairs.append(p); all_summ += s; all_nulls.append(n)
    p, s, n = run_test("labels", "subclass", label_tables(), pair_labels, rng)
    check("labels", "subclass", p)
    all_pairs.append(p); all_summ += s; all_nulls.append(n)

    os.makedirs(OUTD, exist_ok=True)
    pd.concat(all_pairs).to_csv(f"{OUTD}/pairs.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(all_summ).to_csv(f"{OUTD}/null_summary.tsv", sep="\t", index=False, float_format="%.6g")
    pd.concat(all_nulls).to_csv(f"{OUTD}/null_means.tsv.gz", sep="\t", index=False, float_format="%.6g")
    outs = ["pairs.tsv", "null_summary.tsv", "null_means.tsv.gz"]
    json.dump({"script": "de_permutation_null/de_permutation_null.py", "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": os.environ.get("PSY_DATA_VERSION", "psychENCODE-reanalysis results_v2.1.2_limma (v2.1.2 CTAs and author labels, QC-masked "
                               "pseudobulks, limma-voom); Emani et al. 2024 published DEGs"),
               "reanalysis_manifest_sha256": sha(f"{R}/manifest/manifest.json"),
               "seed": SEED, "n_perm_celltype": N_PERM_CT, "n_perm_gene": N_PERM_GENE, "min_genes": MIN_GENES,
               "started_at": started, "finished_at": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
               "inputs": {p: {"sha256": sha(p), "mtime": datetime.datetime.fromtimestamp(os.path.getmtime(p)).isoformat()}
                          for p in sorted(INPUTS)},
               "outputs": {o: sha(f"{OUTD}/{o}") for o in outs}},
              open(f"{OUTD}/manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
