#!/usr/bin/env python
"""Fraction of author-labeled and author-unlabeled cells that Scrublet flags as doublets, from saved QC_COUNTS flags.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/doublet_fractions.py --organism <org>
Reads results/<organism>/qc_counts/<study>_cell_flags.tsv.gz (predicted_doublet: Scrublet's own call from
sc.pp.scrublet with its automatic threshold, run with batch_key=sample_id, i.e. per sample, in qc_counts_local.py) and
../cutoff_eval/results/<organism>/qc_distribution/qc_per_cell.tsv.gz (author_unlabeled per cell). Cells join on
(study, sample_id, cell_id); sample_id is the second "_" token of qc_per_cell's query. Studies: in_fig_s4 in
results/<organism>/mad_sweep/mad_auc.tsv. Does not rerun Scrublet.
Fractions are per sample first, then the mean over samples within study (a sample counts toward a group only if it
has cells in that group); the summary is the median over studies. Cells are never pooled across studies.
Writes results/<organism>/doublets/: doublet_fractions.tsv (per study), doublet_fractions_per_sample.tsv,
doublet_fractions_summary.tsv and manifest.json.
"""
import argparse, datetime, hashlib, json, os, subprocess
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(ROOT)
ap = argparse.ArgumentParser()
ap.add_argument("--organism", required=True, choices=["homo_sapiens", "mus_musculus"])
a = ap.parse_args()
OUT = f"{ROOT}/results/{a.organism}/doublets"
os.makedirs(OUT, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


auc_f = f"{ROOT}/results/{a.organism}/mad_sweep/mad_auc.tsv"
pc_f = f"{REPO}/cutoff_eval/results/{a.organism}/qc_distribution/qc_per_cell.tsv.gz"
pc_man = f"{REPO}/cutoff_eval/results/{a.organism}/qc_distribution/manifest.json"
auc = pd.read_csv(auc_f, sep="\t")
studies = sorted(set(auc.loc[auc.in_fig_s4 & ~auc.study.str.startswith("pooled"), "study"]))
inputs = {auc_f: sha(auc_f), pc_f: sha(pc_f), pc_man: sha(pc_man)}

pc = pd.read_csv(pc_f, sep="\t", usecols=["study", "query", "cell_id", "author_unlabeled"], dtype=str)
pc = pc[pc.study.isin(studies)]
pc["sample_id"] = [q[len(s) + 1:].split("_")[0] for s, q in zip(pc.study, pc["query"])]
pc["author_unlabeled"] = pc.author_unlabeled.map({"True": True, "False": False})

join, per_sample = {}, []
for s in studies:
    f = f"{ROOT}/results/{a.organism}/qc_counts/{s}_cell_flags.tsv.gz"
    inputs[f] = sha(f)
    m = f.replace("_cell_flags.tsv.gz", "_manifest.json")
    inputs[m] = sha(m)
    fl = pd.read_csv(f, sep="\t", dtype={"sample_id": str, "cell_id": str}, usecols=["sample_id", "cell_id", "predicted_doublet"])
    fl = fl.drop_duplicates(["sample_id", "cell_id"])
    q = pc[pc.study == s].drop_duplicates(["sample_id", "cell_id"])
    j = q.merge(fl, on=["sample_id", "cell_id"], how="inner")
    join[s] = {"qc_per_cell": len(q), "flags": len(fl), "joined": len(j),
               "doublet_status": json.load(open(m))["doublet_status"]}
    g = j.groupby(["sample_id", "author_unlabeled"]).predicted_doublet.agg(["size", "mean"]).unstack()
    ps = pd.DataFrame({"organism": a.organism, "study": s, "sample_id": g.index,
                       "n_labeled": g[("size", False)].fillna(0).astype(int).values if ("size", False) in g else 0,
                       "n_unlabeled": g[("size", True)].fillna(0).astype(int).values if ("size", True) in g else 0,
                       "frac_labeled_doublet": g[("mean", False)].values if ("mean", False) in g else float("nan"),
                       "frac_unlabeled_doublet": g[("mean", True)].values if ("mean", True) in g else float("nan")})
    per_sample.append(ps)

ps = pd.concat(per_sample, ignore_index=True)
st = ps.groupby(["organism", "study"]).agg(
    n_labeled=("n_labeled", "sum"), n_unlabeled=("n_unlabeled", "sum"),
    frac_labeled_doublet=("frac_labeled_doublet", "mean"), frac_unlabeled_doublet=("frac_unlabeled_doublet", "mean"),
    n_samples=("sample_id", "size")).reset_index()
summ = pd.DataFrame([{"organism": a.organism, "group": grp, "n_studies": int(st[c].notna().sum()),
                      "median_frac_doublet": st[c].median(), "min": st[c].min(), "max": st[c].max()}
                     for grp, c in (("labeled", "frac_labeled_doublet"), ("unlabeled", "frac_unlabeled_doublet"))])
outs = {"doublet_fractions.tsv": st, "doublet_fractions_per_sample.tsv": ps, "doublet_fractions_summary.tsv": summ}
for n, d in outs.items():
    d.to_csv(f"{OUT}/{n}", sep="\t", index=False, float_format="%.5g")


def git(*x):
    return subprocess.run(["git", "-C", REPO, *x], capture_output=True, text=True).stdout.strip()


man = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
       "script_sha256": sha(os.path.abspath(__file__)),
       "data_version": {"organism": a.organism, "studies": studies,
                        "qc_per_cell_data_version": json.load(open(pc_man)).get("data_version"),
                        "qc_per_cell_timestamp": json.load(open(pc_man)).get("timestamp"),
                        "flags_generated_at_utc": {s: json.load(open(f"{ROOT}/results/{a.organism}/qc_counts/{s}_manifest.json"))
                                                   .get("generated_at_utc") for s in studies}},
       "doublet_flag": "predicted_doublet from sc.pp.scrublet (automatic threshold), batch_key=sample_id unless a sample had <30 cells",
       "aggregation": "per sample, mean over samples within study, median over studies",
       "join": join, "inputs": inputs, "outputs": {n: sha(f"{OUT}/{n}") for n in outs}}
json.dump(man, open(f"{OUT}/manifest.json", "w"), indent=1)
print(st.to_string()); print(summ.to_string()); print(json.dumps(join, indent=1))
