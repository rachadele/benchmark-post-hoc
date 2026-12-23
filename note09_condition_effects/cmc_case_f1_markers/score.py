"""Marker scores for the CMC scored cells (100 per sample) from reference-derived markers.

Step 1 (markers): one-vs-rest Wilcoxon tests in the whole-cortex Census 2024-07-01 ref_500 reference
(SEA-AD DLPFC/MTG + Allen neocortex; no CMC cells), normalize_total 1e4 + log1p. Markers per label =
top N genes by Wilcoxon score with log2FC > 1 and detection in the label >= 0.25, restricted to genes in
the CMC Gemma h5ads. Labels: the 19 reference subclasses plus two group labels the classifiers emit
(deep layer non-IT, Vascular). Pairwise markers (sensitivity): label A vs label B only, for every
(author, classifier) pair seen among the disagreement cells.
Step 2 (scores): per sample, all nuclei of the Gemma h5ad, normalize_total 1e4 + log1p, then
scanpy score_genes (mean of markers minus mean of expression-matched control genes) per marker set.
Scores are kept for the 100 scored cells. Writes markers.tsv, pairwise_markers.tsv, cell_scores.parquet.
"""
import hashlib, json, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scanpy as sc
HERE = Path(__file__).resolve().parent
ROOT = Path("/space/grp/rschwartz/rschwartz")
REF = ROOT/"eval-references/2024-07-01/homo_sapiens/dataset_id/SCT/gap_false/ref_500/refs/scvi_integrated/whole_cortex.h5ad"
QDIR = ROOT/"get_gemma_data.nf/all_homo_sapiens_samples/h5ad/CMC"
CELLS = ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1/cells.parquet"
N_TOP = [20, 50]; SEED = 0
GROUPS = {"deep layer non-IT": ["L5 ET", "L5/6 NP", "L6 CT", "L6b"], "Vascular": ["VLMC", "Pericyte", "Endothelial"]}

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def disagreement_pairs():
    c = pd.read_parquet(CELLS, columns=["query", "cell_id", "method", "subclass", "predicted_subclass"])
    p = c.pivot(index=["query", "cell_id"], columns="method", values="predicted_subclass").astype(str)
    au = c.drop_duplicates(["query", "cell_id"]).set_index(["query", "cell_id"]).subclass.astype(str).reindex(p.index)
    nw = p.ne(au, axis=0).sum(axis=1)
    pairs = set()
    for i in p.index[nw == 3]:
        for b in set(p.loc[i]): pairs.add((au[i], b))
    return pairs

def markers():
    r = ad.read_h5ad(REF)
    q = ad.read_h5ad(sorted(QDIR.glob("CMC_*.h5ad"))[0], backed="r"); qgenes = set(q.var_names)
    r.var_names = r.var.feature_id.astype(str).values
    r = r[:, [g for g in r.var_names if g in qgenes]].copy()
    sym = dict(zip(r.var_names, r.var.feature_name.astype(str)))
    sc.pp.normalize_total(r, target_sum=1e4); sc.pp.log1p(r)
    r.obs["subclass"] = r.obs.subclass.astype(str)
    rows = []
    sc.tl.rank_genes_groups(r, "subclass", method="wilcoxon", pts=True, key_added="ovr")
    for g in sorted(r.obs.subclass.unique()):
        for n in N_TOP: rows += [dict(label=g, n_top=n, rank=k+1, gene=x, symbol=sym[x]) for k, x in enumerate(top_ovr(r, g, n))]
    for grp, mem in GROUPS.items():
        r.obs["grp"] = np.where(r.obs.subclass.isin(mem), grp, "other")
        sc.tl.rank_genes_groups(r, "grp", groups=[grp], reference="rest", method="wilcoxon", pts=True, key_added="g")
        for n in N_TOP:
            d = sc.get.rank_genes_groups_df(r, group=grp, key="g")
            d = d[(d.logfoldchanges > 1) & (d.pct_nz_group >= 0.25)].sort_values("scores", ascending=False).names.head(n)
            rows += [dict(label=grp, n_top=n, rank=k+1, gene=x, symbol=sym[x]) for k, x in enumerate(d)]
    M = pd.DataFrame(rows); M.to_csv(HERE/"markers.tsv", sep="\t", index=False)
    # pairwise markers for observed (author, classifier) pairs where both are reference subclasses
    P = []
    labs = set(r.obs.subclass)
    for a_, b_ in sorted(disagreement_pairs()):
        if a_ not in labs or b_ not in labs: continue
        sub = r[r.obs.subclass.isin([a_, b_])].copy()
        sc.tl.rank_genes_groups(sub, "subclass", groups=[a_, b_], method="wilcoxon", pts=True, key_added="pw")
        for up in (a_, b_):
            d = sc.get.rank_genes_groups_df(sub, group=up, key="pw")
            d = d[(d.logfoldchanges > 1) & (d.pct_nz_group >= 0.25)].sort_values("scores", ascending=False).names.head(20)
            P += [dict(author=a_, classifier=b_, up_in=up, rank=k+1, gene=x, symbol=sym[x]) for k, x in enumerate(d)]
    pd.DataFrame(P).to_csv(HERE/"pairwise_markers.tsv", sep="\t", index=False)
    print("markers per label:\n", M.groupby(["n_top", "label"]).size().unstack(0).to_string(), flush=True)

def top_ovr(r, g, n):
    d = sc.get.rank_genes_groups_df(r, group=g, key="ovr")
    d = d[(d.logfoldchanges > 1) & (d.pct_nz_group >= 0.25)].sort_values("scores", ascending=False)
    return d.names.head(n).tolist()

def score_one(job):
    path, cells, sets = job
    a = ad.read_h5ad(path)
    a.obs_names = a.obs.cell_id.astype(str).values
    assert not a.obs_names.duplicated().any()
    tot = np.asarray(a.X.sum(1)).ravel()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    out = pd.DataFrame(index=pd.Index(cells, name="cell_id"))
    missing = set(cells) - set(a.obs_names); assert not missing, (path, list(missing)[:3])
    for k, genes in sets.items():
        g = [x for x in genes if x in a.var_names]
        sc.tl.score_genes(a, g, score_name="s", random_state=SEED, ctrl_size=50, n_bins=25)
        out[k] = a.obs.loc[cells, "s"].values
    out["total_counts_h5ad"] = pd.Series(tot, index=a.obs_names).loc[cells].values
    out["n_nuclei_sample"] = a.n_obs
    return out.reset_index()

def scores():
    c = pd.read_parquet(CELLS, columns=["query", "sample_id", "sample_name", "cell_id"]).drop_duplicates(["query", "cell_id"])
    M = pd.read_csv(HERE/"markers.tsv", sep="\t"); P = pd.read_csv(HERE/"pairwise_markers.tsv", sep="\t")
    sets = {f"ovr{n}|{l}": d.gene.tolist() for (n, l), d in M.groupby(["n_top", "label"])}
    sets |= {f"pw|{a_}|{b_}|{u}": d.gene.tolist() for (a_, b_, u), d in P.groupby(["author", "classifier", "up_in"])}
    jobs, hashes = [], {}
    for (q, sid, sn), d in c.groupby(["query", "sample_id", "sample_name"]):
        p = QDIR/f"CMC_{sid}_{sn}.h5ad"; jobs.append((p, d.cell_id.astype(str).tolist(), sets)); hashes[str(p)] = sha(p)
    with ProcessPoolExecutor(8) as ex: res = list(ex.map(score_one, jobs))
    qs = [j[0] for j in jobs]
    S = pd.concat([r_.assign(h5ad=str(p)) for r_, p in zip(res, qs)], ignore_index=True)
    S.to_parquet(HERE/"cell_scores.parquet")
    inp = {str(REF): sha(REF), str(CELLS): sha(CELLS),
           f"{QDIR} (100 CMC h5ads; sha256 of concatenated sha256s in sample order)": hashlib.sha256("".join(hashes[k] for k in sorted(hashes)).encode()).hexdigest()}
    json.dump(inp, open(HERE/"inputs.json", "w"), indent=1)
    print(S.shape, flush=True)

if __name__ == "__main__":
    {"markers": markers, "scores": scores}[sys.argv[1]]()
