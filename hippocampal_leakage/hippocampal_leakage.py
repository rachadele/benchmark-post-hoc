#!/usr/bin/env python3
"""Count non-hippocampal query cells predicted as hippocampal subclasses.

Successor to cell-assignment-metrics/docs/check_hippo_contamination.awk, which
read a combined predicted_meta table from older runs. This version walks the
per-sample predictions.<cutoff>.tsv.gz files of one eval-pipeline run directory
and uses the hippocampal subclasses (class == "Hippocampal neuron") in the
mouse census map.

Usage:
  hippocampal_leakage.py --results <run>/ref_100 --mapping census_map_mouse_author.tsv \
      --cutoffs 0 0.05 --outdir .
Stdlib only.
"""
import argparse, csv, glob, gzip, hashlib, json, os, sys, datetime
from collections import Counter, defaultdict

HIPPO_STUDIES = {"GSE185454": "hippocampal", "GSE247339.1": "hippocampal",
                 "GSE214244.1": "borderline (entorhinal cortex)"}
HIPPO_REFS = ["whole_cortex",
              "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_10x",
              "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_SMART-Seq_v4"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results", required=True, help="dir holding cutoff_<x>/<method>/<study>/<ref>/")
    p.add_argument("--mapping", required=True)
    p.add_argument("--cutoffs", nargs="+", default=["0", "0.05"])
    p.add_argument("--outdir", required=True)
    a = p.parse_args()

    with open(a.mapping) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    hippo_class = "Hippocampal neuron"
    hippo_sub = sorted({r["subclass"] for r in rows if r["class"] == hippo_class})

    counts = defaultdict(lambda: [0, 0])  # key -> [n_scored, n_hippo]
    labels = defaultdict(Counter)          # key -> Counter of "study:true>pred"
    cells = []
    inputs = []
    for cut in a.cutoffs:
        for path in sorted(glob.glob(os.path.join(a.results, f"cutoff_{cut}", "*", "*", "*", "*",
                                                  "predicted_meta", "*.tsv.gz"))):
            parts = path.split(os.sep)
            method, study, ref, sample = parts[-6], parts[-5], parts[-4], parts[-3]
            if ref not in HIPPO_REFS:
                continue
            inputs.append(path)
            group = HIPPO_STUDIES.get(study, "non-hippocampal")
            key = (group, method, ref, cut)
            with gzip.open(path, "rt") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    counts[key][0] += 1
                    ps, pc = r.get("predicted_subclass", ""), r.get("predicted_class", "")
                    if ps in hippo_sub or pc == hippo_class:
                        counts[key][1] += 1
                        labels[key][f"{study}:{r.get('subclass','')}>{ps}"] += 1
                        cells.append([group, method, ref, cut, study, sample, r.get("cell_id", ""),
                                      r.get("region", ""), r.get("subclass", ""), ps, pc,
                                      r.get("confidence", "")])

    os.makedirs(a.outdir, exist_ok=True)
    summ = os.path.join(a.outdir, "hippocampal_leakage_summary.tsv")
    with open(summ, "w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["query_group", "method", "reference", "cutoff", "n_cells_scored",
                    "n_pred_hippocampal", "pct_pred_hippocampal", "study:true>predicted (n)"])
        for key in sorted(counts):
            n, h = counts[key]
            lab = "; ".join(f"{k} ({v})" for k, v in labels[key].most_common())
            w.writerow([*key, n, h, f"{100 * h / n:.3f}" if n else "NA", lab])
    cellf = os.path.join(a.outdir, "hippocampal_leakage_cells.tsv")
    with open(cellf, "w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["query_group", "method", "reference", "cutoff", "study", "sample", "cell_id",
                    "query_region", "true_subclass", "predicted_subclass", "predicted_class",
                    "confidence"])
        w.writerows(cells)

    manifest = {
        "script": os.path.abspath(__file__), "script_sha256": sha256(os.path.abspath(__file__)),
        "command": " ".join(sys.argv),
        "timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "data_version": "census-map-fixes / census 2024-07-01 / mus_musculus / subsample_query 100 / ref_100",
        "results_dir": os.path.abspath(a.results),
        "mapping": {"path": os.path.abspath(a.mapping), "sha256": sha256(a.mapping)},
        "hippocampal_subclasses": hippo_sub, "hippocampal_class": hippo_class,
        "references": HIPPO_REFS, "study_groups": HIPPO_STUDIES, "cutoffs": a.cutoffs,
        "outputs": {os.path.basename(x): sha256(x) for x in (summ, cellf)},
        "inputs": [{"path": x, "sha256": sha256(x), "mtime": datetime.datetime.fromtimestamp(
            os.path.getmtime(x)).isoformat(timespec="seconds")} for x in inputs],
    }
    with open(os.path.join(a.outdir, "manifest.json"), "w") as f:
        json.dump(manifest, f, indent=1)
    print(f"{len(inputs)} files, {len(cells)} hippocampal calls", file=sys.stderr)


if __name__ == "__main__":
    main()
