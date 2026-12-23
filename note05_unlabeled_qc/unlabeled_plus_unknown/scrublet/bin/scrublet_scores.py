#!/usr/bin/env python
"""Rerun Scrublet exactly as qc_counts_local.py (lines 78-85) did and keep each cell's doublet_score.

Run inside the QC_COUNTS container (commands.sh in results/<organism>/doublet_scores/ has the exact calls):
  score:     python bin/scrublet_scores.py score --organism <org> [STUDY ...]
  summarize: python bin/scrublet_scores.py summarize --organism <org>
"score" reads the same raw Gemma mex folders as qc_counts_local.py, through its own read_study(), and repeats its steps up
to Scrublet: obs names <barcode>_<sample_id>, sc.pp.scrublet with batch_key=sample_id unless a sample has fewer than 30
cells, scanpy defaults otherwise (random_state=0, automatic threshold per batch). Writes <study>_doublet_scores.tsv.gz
(study, sample_id, cell_id, doublet_score, predicted_doublet) and <study>_scrublet_thresholds.tsv. The saved
qc_counts/<study>_cell_flags.tsv.gz files are only read.
"summarize" joins the scores to the saved flags (reproduction check) and to author_unlabeled from
cutoff_eval/results/<organism>/qc_distribution/qc_per_cell.tsv.gz on (study, sample_id, cell_id). AUC of doublet_score,
unlabeled as the higher class (ties count half), per sample when the sample has at least MIN_CELLS labeled and
MIN_CELLS unlabeled cells, then the mean over those samples; a study with no such sample gets one AUC over its cells.
doublet_score_auc_pooled.tsv: one AUC per study over all its cells pooled (as the Figure S4 confidence and MAD AUCs),
then mean, median, min and max over studies.
Flag fractions (predicted_doublet) per sample, mean within study, median over studies. Studies: in_fig_s4 in
results/<organism>/mad_sweep/mad_auc.tsv.
"""
import argparse, datetime, hashlib, json, os, platform, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import rankdata

BIN = Path(__file__).resolve().parent
ROOT, REPO = BIN.parent, BIN.parent.parent
sys.path.insert(0, str(BIN))
from studies import ORGANISMS  # noqa: E402

MIN_CELLS = 20
BIG = 50 * 1024 ** 2  # per-cell files above this stay out of git


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def fig_s4_studies(org):
    a = pd.read_csv(ROOT / f"results/{org}/mad_sweep/mad_auc.tsv", sep="\t")
    return sorted(set(a.loc[a.in_fig_s4 & ~a.study.str.startswith("pooled"), "study"]))


def score(org, studies, out):
    import scanpy as sc
    import qc_counts_local as q  # imports qc_utils from SC_PIPELINE_DIR, as QC_COUNTS did
    q.MEX = Path(ORGANISMS[org]["gemma_dir"]) / "mex"
    for s in studies:
        t0 = datetime.datetime.now(datetime.timezone.utc)
        adata, inputs, skipped = q.read_study(s)
        adata.obs["cell_id"] = adata.obs.index
        adata.obs_names = adata.obs["cell_id"].astype(str) + "_" + adata.obs["sample_id"].astype(str)
        # same call as qc_counts_local.py:78-85
        batch_key = None if (adata.obs["sample_id"].value_counts() < 30).any() else "sample_id"
        sc.pp.scrublet(adata, batch_key=batch_key)
        o = adata.obs[["sample_id", "cell_id", "doublet_score", "predicted_doublet"]].copy()
        o.insert(0, "study", s)
        o.to_csv(out / f"{s}_doublet_scores.tsv.gz", sep="\t", index=False)
        b = adata.uns["scrublet"].get("batches", {"all": adata.uns["scrublet"]})
        pd.DataFrame([{"study": s, "sample_id": k, "threshold": v.get("threshold")} for k, v in b.items()]).to_csv(
            out / f"{s}_scrublet_thresholds.tsv", sep="\t", index=False)
        man = {"study": s, "batch_key": batch_key, "random_state": 0, "skipped_samples": skipped,
               "started_utc": t0.isoformat(), "finished_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
               "scanpy": sc.__version__, "python": platform.python_version(), "inputs_sha256": inputs,
               "script_sha256": sha(__file__), "qc_counts_local_sha256": sha(BIN / "qc_counts_local.py")}
        (out / f"{s}_score_manifest.json").write_text(json.dumps(man, indent=1))
        print(s, len(o), int(o.predicted_doublet.sum()), batch_key, flush=True)


def auc(score, unl):
    r = rankdata(score)
    n1, n0 = unl.sum(), (~unl).sum()
    return (r[unl].sum() - n1 * (n1 + 1) / 2) / (n1 * n0) if n1 and n0 else np.nan


def summarize(org, studies, out):
    pc_f = REPO / f"cutoff_eval/results/{org}/qc_distribution/qc_per_cell.tsv.gz"
    pc = pd.read_csv(pc_f, sep="\t", usecols=["study", "query", "cell_id", "author_unlabeled"], dtype=str)
    pc = pc[pc.study.isin(studies)]
    pc["sample_id"] = [x[len(s) + 1:].split("_")[0] for s, x in zip(pc.study, pc["query"])]
    pc["unlabeled"] = pc.author_unlabeled.map({"True": True, "False": False})
    inputs = {str(pc_f): sha(pc_f)}
    repro, ps, st, pooled = [], [], [], []
    for s in studies:
        sf, ff = out / f"{s}_doublet_scores.tsv.gz", ROOT / f"results/{org}/qc_counts/{s}_cell_flags.tsv.gz"
        inputs[str(ff)] = sha(ff)
        d = pd.read_csv(sf, sep="\t", dtype={"sample_id": str, "cell_id": str})
        f = pd.read_csv(ff, sep="\t", dtype={"sample_id": str, "cell_id": str}, usecols=["sample_id", "cell_id", "predicted_doublet"])
        m = d.merge(f, on=["sample_id", "cell_id"], suffixes=("_rerun", "_saved"))
        repro.append({"organism": org, "study": s, "n_rerun": len(d), "n_saved": len(f), "n_joined": len(m),
                      "agreement": (m.predicted_doublet_rerun == m.predicted_doublet_saved).mean(),
                      "n_disagree": int((m.predicted_doublet_rerun != m.predicted_doublet_saved).sum()),
                      "n_doublet_rerun": int(m.predicted_doublet_rerun.sum()), "n_doublet_saved": int(m.predicted_doublet_saved.sum())})
        j = pc[pc.study == s].merge(d, on=["sample_id", "cell_id"])
        for sid, t in j.groupby("sample_id"):
            u = t.unlabeled.values
            ok = u.sum() >= MIN_CELLS and (~u).sum() >= MIN_CELLS
            ps.append({"organism": org, "study": s, "sample_id": sid, "n_labeled": int((~u).sum()), "n_unlabeled": int(u.sum()),
                       "auc": auc(t.doublet_score.values, u) if ok else np.nan, "auc_eligible": ok,
                       "frac_labeled_doublet": t.predicted_doublet[~u].mean() if (~u).any() else np.nan,
                       "frac_unlabeled_doublet": t.predicted_doublet[u].mean() if u.any() else np.nan})
        pooled.append({"organism": org, "study": s, "n_labeled": int((~j.unlabeled).sum()), "n_unlabeled": int(j.unlabeled.sum()),
                       "n_samples": j.sample_id.nunique(), "auc_pooled": auc(j.doublet_score.values, j.unlabeled.values)})
        p = pd.DataFrame([r for r in ps if r["study"] == s])
        elig = p[p.auc_eligible]
        st.append({"organism": org, "study": s, "n_labeled": int((~j.unlabeled).sum()), "n_unlabeled": int(j.unlabeled.sum()),
                   "n_samples": len(p), "n_samples_auc": len(elig),
                   "auc": elig.auc.mean() if len(elig) else auc(j.doublet_score.values, j.unlabeled.values),
                   "auc_level": "per_sample_mean" if len(elig) else "per_study",
                   "frac_labeled_doublet": p.frac_labeled_doublet.mean(), "frac_unlabeled_doublet": p.frac_unlabeled_doublet.mean(),
                   "n_cells_unjoined": int((pc.study == s).sum() - len(j))})
    st = pd.DataFrame(st)
    summ = pd.DataFrame([{"organism": org, "n_studies": len(st), "mean_auc": st.auc.mean(), "median_auc": st.auc.median(),
                          "median_frac_labeled_doublet": st.frac_labeled_doublet.median(),
                          "median_frac_unlabeled_doublet": st.frac_unlabeled_doublet.median()}])
    # as Fig S4 confidence and MAD AUCs: one AUC per study over all its cells pooled, then mean/median/range over studies
    pooled = pd.DataFrame(pooled)
    a_ = pooled.auc_pooled
    pooled = pd.concat([pooled, pd.DataFrame([{"organism": org, "study": "mean_over_studies", "auc_pooled": a_.mean()},
                                              {"organism": org, "study": "median_over_studies", "auc_pooled": a_.median()},
                                              {"organism": org, "study": "min_over_studies", "auc_pooled": a_.min()},
                                              {"organism": org, "study": "max_over_studies", "auc_pooled": a_.max()}])], ignore_index=True)
    pooled = pooled.astype({c: "Int64" for c in ("n_labeled", "n_unlabeled", "n_samples")})
    outs = {"doublet_score_auc_pooled.tsv": pooled, "scrublet_reproduction.tsv": pd.DataFrame(repro), "doublet_score_auc_per_sample.tsv": pd.DataFrame(ps),
            "doublet_score_auc.tsv": st, "doublet_score_summary.tsv": summ}
    for n, df in outs.items():
        df.to_csv(out / n, sep="\t", index=False, float_format="%.5g")
    per_cell = {}
    for s in studies:
        for n in (f"{s}_doublet_scores.tsv.gz", f"{s}_scrublet_thresholds.tsv", f"{s}_score_manifest.json"):
            per_cell[n] = {"sha256": sha(out / n), "bytes": (out / n).stat().st_size, "in_git": (out / n).stat().st_size <= BIG}
    pcm = json.load(open(pc_f.parent / "manifest.json"))
    git = lambda *x: subprocess.run(["git", "-C", str(REPO), *x], capture_output=True, text=True).stdout.strip()
    man = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script_sha256": sha(__file__),
           "data_version": {"organism": org, "studies": studies, "mex_dir": ORGANISMS[org]["gemma_dir"] + "/mex",
                            "qc_per_cell_data_version": pcm.get("data_version"), "qc_per_cell_timestamp": pcm.get("timestamp")},
           "scrublet": "sc.pp.scrublet, batch_key=sample_id unless a sample has <30 cells, defaults (random_state=0, automatic threshold)",
           "auc_pooled": "doublet_score_auc_pooled.tsv: one AUC per study over all its cells, then mean/median/min/max over studies",
           "auc": f"unlabeled higher; per sample if >= {MIN_CELLS} labeled and >= {MIN_CELLS} unlabeled cells, mean within study; else per study",
           "inputs": inputs, "per_study_files": per_cell,
           "files_not_in_git_over_50MB": [n for n, v in per_cell.items() if not v["in_git"]],
           "outputs": {n: sha(out / n) for n in outs}}
    (out / "manifest.json").write_text(json.dumps(man, indent=1))
    for n in ("scrublet_reproduction.tsv", "doublet_score_auc.tsv", "doublet_score_summary.tsv", "doublet_score_auc_pooled.tsv"):
        print(outs[n].to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["score", "summarize"])
    ap.add_argument("--organism", required=True, choices=sorted(ORGANISMS))
    ap.add_argument("studies", nargs="*")
    a = ap.parse_args()
    out = ROOT / f"results/{a.organism}/doublet_scores"
    out.mkdir(parents=True, exist_ok=True)
    st = a.studies or fig_s4_studies(a.organism)
    (score if a.mode == "score" else summarize)(a.organism, st, out)
