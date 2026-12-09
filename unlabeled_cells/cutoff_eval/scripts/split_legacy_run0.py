#!/usr/bin/env python
"""Rewrite the mouse cutoff 0 run of the old pipeline (unsplit census-map-fixes taxonomy) under the split
Glutamatergic family of annotation-benchmark main, so that nextflow_eval_pipeline/scripts/rebuild_cutoff_metrics.py
can rescore it at every cutoff. No prediction is repeated.

The old run's work dirs are gone, so annotation-benchmark/scripts/legacy_predict_dir.py cannot rebuild a stage 1 dir.
This script applies the same rules as annotation-benchmark/scripts/make_split_predict_dir.py to the old pipeline's
per-cell files instead:
  * predicted_meta/*.predictions.0.0.tsv.gz: truth subclass/class/family/global rewritten from the author cell_type with
    the study's relabel table and the split hierarchy. The predicted columns of these files were already coarsened to the
    truth level by utils.map_valid_labels, so the raw top subclass comes from the unlabeled_cells table (it lists every
    query cell, joined on cell_id), is re-aggregated with the split hierarchy (utils.aggregate_labels) and coarsened again
    with utils.map_valid_labels, as classify_all does. Confidence is unchanged;
  * unlabeled_qc/*.unlabeled_cells.0.0.tsv.gz: linked unchanged (only predicted_subclass and confidence are read);
  * refs/<ref>.ref_counts.tsv: rebuilt from <ref>.obs.tsv with the split hierarchy.
Check: the same rewrite with the old hierarchy and relabel tables (--old_mapping, --old_relabel_q_dir) must reproduce
every truth and predicted column of the old files exactly. It stops if subclass, class or global truth changes outside the coarse author labels, or if reference subclass, class
or global counts change. It refuses to write into an existing --out.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python scripts/split_legacy_run0.py --out <new cutoff_0 dir>
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import argparse, datetime, glob, hashlib, json, os, subprocess, sys
import pandas as pd

AB = f"{paths.WORKSPACE}/annotation-benchmark"
sys.path.insert(0, f"{AB}/lib")
import contextlib, io  # noqa: E402
from utils import aggregate_labels, map_valid_labels  # noqa: E402

KEYS = ["subclass", "class", "family", "global"]
METHODS = ["scvi_knn", "scvi_rf", "seurat"]
OLD = f"{paths.NF_RESULTS}/census-map-fixes_with_unlabeled_test/mus_musculus/ratio_native/ref_500/cutoff_0"
REFS = f"{paths.NF_RESULTS}/cache/refs/census-map-fixes/mus_musculus/2024-07-01/brain/dataset_id/sub_500/refs"
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--run0", default=OLD)
ap.add_argument("--refs", default=REFS)
ap.add_argument("--mapping", default=f"{AB}/meta/census_map_mouse_author.tsv")
ap.add_argument("--relabel_q_dir", default=f"{AB}/meta/relabel_mus_musculus")
ap.add_argument("--old_mapping", required=True, help="hierarchy the old run used (annotation-benchmark 2d3ce91^ census_map_mouse_author.tsv)")
ap.add_argument("--old_relabel_q_dir", default=f"{paths.WORKSPACE}/nextflow_eval_pipeline/meta/relabel_mus_musculus")
ap.add_argument("--out", required=True)
ap.add_argument("--limit", type=int, default=None, help="only the first N files per method (smoke test)")
a = ap.parse_args()
if os.path.exists(a.out):
    sys.exit(f"{a.out} exists; refusing to overwrite")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


mapping = pd.read_csv(a.mapping, sep="\t")
relabels = {os.path.basename(f).replace("_relabel.tsv", ""): pd.read_csv(f, sep="\t")
            for f in glob.glob(f"{a.relabel_q_dir}/*_relabel.tsv")}

old_mapping = pd.read_csv(a.old_mapping, sep="\t")
old_relabels = {os.path.basename(f).replace("_relabel.tsv", ""): pd.read_csv(f, sep="\t")
                for f in glob.glob(f"{a.old_relabel_q_dir}/*_relabel.tsv")}


def rewrite(q, raw, relabel, mp):
    """Truth from cell_type, prediction from the raw top subclass, as classify_all writes them at cutoff 0."""
    new = q.drop(columns=KEYS).merge(relabel, on="cell_type", how="left", validate="m:1")
    if new["subclass"].isna().any():
        raise ValueError(f"unmapped cell types {sorted(new.loc[new.subclass.isna(), 'cell_type'].unique())}")
    new = aggregate_labels(new, mapping_df=mp, ref_keys=KEYS, predicted=False)
    new["predicted_subclass"] = raw["predicted_subclass"].values
    new = aggregate_labels(new, mapping_df=mp, ref_keys=KEYS, predicted=True)
    with contextlib.redirect_stdout(io.StringIO()):
        new = map_valid_labels(new, KEYS, mp)
    return new[q.columns]


# references
out_refs = f"{a.out}/refs"
os.makedirs(out_refs)
for f in sorted(glob.glob(f"{a.refs}/*.ref_counts.tsv")):
    name = os.path.basename(f).replace(".ref_counts.tsv", "")
    old = pd.read_csv(f, sep="\t")
    obs = pd.read_csv(f"{a.refs}/{name}.obs.tsv", sep="\t", usecols=["author_cell_type"], low_memory=False).merge(mapping, on="author_cell_type", how="left")
    new = pd.DataFrame([{"key": k, "label": l, "ref_support": int(n)} for k in KEYS for l, n in obs[k].value_counts().items()])
    for k in ("subclass", "class", "global"):
        if not old[old.key == k].set_index("label").ref_support.sort_index().equals(new[new.key == k].set_index("label").ref_support.sort_index()):
            sys.exit(f"{name}: {k} reference counts changed")
    new.to_csv(f"{out_refs}/{name}.ref_counts.tsv", sep="\t", index=False)

# per-cell files
changed, n = {}, 0
for m in METHODS:
    for p in sorted(glob.glob(f"{a.run0}/{m}/*/*/*/predicted_meta/*.predictions.0.0.tsv.gz"))[:a.limit]:
        rel = os.path.relpath(p, a.run0)
        study = rel.split("/")[1]
        q = pd.read_csv(p, sep="\t", low_memory=False)
        cells = glob.glob(f"{os.path.dirname(os.path.dirname(p))}/unlabeled_qc/*.unlabeled_cells.0.0.tsv.gz")
        assert len(cells) == 1, cells
        raw = pd.read_csv(cells[0], sep="\t", usecols=["cell_id", "predicted_subclass", "confidence"])
        assert raw.cell_id.is_unique and q.cell_id.is_unique
        raw = q[["cell_id"]].merge(raw, on="cell_id", how="left", validate="1:1")
        assert raw.predicted_subclass.notna().all() and (raw.confidence.values == q.confidence.values).all(), rel
        old_chk = rewrite(q, raw, old_relabels[study], old_mapping)
        for c in KEYS + [f"predicted_{k}" for k in KEYS]:
            if not (old_chk[c].astype(str).values == q[c].astype(str).values).all():
                sys.exit(f"{rel}: old hierarchy does not reproduce column {c}")
        new = rewrite(q, raw, relabels[study], mapping)
        for k in KEYS:
            dp = q[f"predicted_{k}"].astype(str) != new[f"predicted_{k}"].astype(str)
            for (o, nn), c in pd.crosstab(q[f"predicted_{k}"][dp], new[f"predicted_{k}"][dp]).stack().items():
                if c: changed[(m, study, f"predicted_{k}", o, nn)] = changed.get((m, study, f"predicted_{k}", o, nn), 0) + int(c)
            diff = q[k].astype(str) != new[k].astype(str)
            bad = diff & (q["subclass"].astype(str) != "Glutamatergic") if k in ("subclass", "class") else (diff if k == "global" else None)
            if bad is not None and bad.any():
                sys.exit(f"{rel}: {k} truth changed for {int(bad.sum())} cells outside coarse labels")
            for (o, nn), c in pd.crosstab(q[k][diff], new[k][diff]).stack().items():
                if c: changed[(m, study, k, o, nn)] = changed.get((m, study, k, o, nn), 0) + int(c)
        os.makedirs(os.path.dirname(f"{a.out}/{rel}"))
        new.to_csv(f"{a.out}/{rel}", sep="\t", index=False, compression="gzip")
        d = os.path.dirname(f"{a.out}/{os.path.relpath(cells[0], a.run0)}")
        os.makedirs(d)
        os.symlink(cells[0], f"{d}/{os.path.basename(cells[0])}")
        n += 1

ch = pd.DataFrame([dict(zip(["method", "study", "key", "old", "new"], k), cells=v) for k, v in sorted(changed.items())])
ch.to_csv(f"{a.out}/split_truth_changes.tsv", sep="\t", index=False)
git = lambda repo, *x: subprocess.run(["git", "-C", repo, *x], capture_output=True, text=True).stdout.strip()
here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "script": os.path.abspath(__file__),
           "git_commit": git(here, "rev-parse", "HEAD"), "script_uncommitted_changes": bool(git(here, "status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"run0": a.run0, "refs": a.refs, "taxonomy": "annotation-benchmark split Glutamatergic family",
                            "annotation_benchmark_commit": git(AB, "rev-parse", "HEAD"), "mapping": a.mapping, "mapping_sha256": sha(a.mapping),
                            "old_mapping_sha256": sha(a.old_mapping), "old_relabel_q_dir": a.old_relabel_q_dir,
                            "relabel_sha256": {f: sha(f) for f in sorted(glob.glob(f"{a.relabel_q_dir}/*_relabel.tsv"))}},
           "n_queries": n}, open(f"{a.out}/split_manifest.json", "w"), indent=1)
print(n, "prediction files rewritten")
print(ch.groupby(["study", "key", "old", "new"]).cells.sum().to_string())
