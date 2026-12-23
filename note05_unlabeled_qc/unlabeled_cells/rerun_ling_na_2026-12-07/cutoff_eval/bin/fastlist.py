"""Replacement for glob(f"{base}/{m}/*/*/*/unlabeled_qc/*.unlabeled_cells.*.tsv.gz") that lists no directories.
Per-sample paths come from the rebuild manifest the scoring run already wrote
(<ref>/cutoff_0/rebuilt_cutoffs/manifest.json, key inputs_sha256, which names every predicted_meta file).
Each predicted_meta path maps to its unlabeled_qc file by name."""
import json, os

def unlabeled_files(base, method):
    base = base.rstrip("/")
    ref_dir, cut_dir = os.path.split(base)
    cut = cut_dir.removeprefix("cutoff_")
    suffix = "0.0" if float(cut) == 0 else cut
    man = json.load(open(f"{ref_dir}/cutoff_0/rebuilt_cutoffs/manifest.json"))["inputs_sha256"]
    pre = f"{ref_dir}/cutoff_0/{method}/"
    out = []
    for p in man:
        if p.startswith(pre) and "/predicted_meta/" in p and p.endswith(".predictions.0.0.tsv.gz"):
            q = (base + "/" + method + "/" + p[len(pre):]).replace("/predicted_meta/", "/unlabeled_qc/")
            out.append(q.removesuffix(".predictions.0.0.tsv.gz") + f".unlabeled_cells.{suffix}.tsv.gz")
    assert out, f"no paths for {method} in manifest"
    return sorted(out)
