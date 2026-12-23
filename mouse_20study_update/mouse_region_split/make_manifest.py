#!/usr/bin/env python3
"""Write manifest.json: sha256, size and mtime of every file in this folder, validation/ and eval_summary_figures/, plus run inputs."""
import hashlib, json, os, datetime, subprocess
H = os.path.dirname(os.path.abspath(__file__))
E = "/space/grp/rschwartz/rschwartz/evaluation_summary.nf/2024-07-01"
NEW = "mus_musculus_region_split_refs_20studies_cap100_2026-12-18"; OLD = "mus_musculus_l4rspaca_refs_20studies_cap100_2026-12-17"
AB = "/space/grp/rschwartz/rschwartz/annotation-benchmark-mouse-extra-studies"
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
def rec(p): return dict(sha256=sha(p), bytes=os.path.getsize(p), mtime=datetime.datetime.fromtimestamp(os.path.getmtime(p)).isoformat(timespec="seconds"))
ins = [f"{E}/{t}/100/dataset_id/SCT/gap_false/aggregated_results/files/{f}" for t in (OLD, NEW) for f in ("sample_results.tsv.gz", "label_results.tsv.gz")]
ins += [f"{AB}/meta/census_map_mouse_author.tsv"] + [f"/cosmos/data/nextflow-eval-pipeline/results/{NEW}/{s}/ref_{n}/{f}" for n in (50, 100, 500)
                                                      for s, f in (("predict", "params.yaml"), ("score_allcutoffs", "score_params.yaml"), ("score_allcutoffs", "score_trace.txt"))]
outs = sorted(os.path.join(d, f) for d in (H, os.path.join(H, "validation"), os.path.join(H, "eval_summary_figures")) for f in os.listdir(d)
              if os.path.isfile(os.path.join(d, f)) and f != "manifest.json" and not f.endswith(".pyc"))
m = dict(generated=datetime.datetime.now().isoformat(timespec="seconds"), data_version=NEW, baseline=OLD, census_version="2024-07-01",
         code=dict(annotation_benchmark=subprocess.check_output(["git", "-C", AB, "rev-parse", "HEAD"], text=True).strip(),
                   evaluation_summary_nf=subprocess.check_output(["git", "-C", "/space/grp/rschwartz/rschwartz/evaluation_summary.nf", "rev-parse", "HEAD"], text=True).strip()),
         results_dir=f"/cosmos/data/nextflow-eval-pipeline/results/{NEW}", evalsum_dir=f"{E}/{NEW}",
         reference_cache="/cosmos/data/nextflow-eval-pipeline/results/cache/refs/mouse_refs_region_split_2026-12-18",
         inputs={p: rec(p) for p in ins}, outputs={p: rec(p) for p in outs})
json.dump(m, open(os.path.join(H, "manifest.json"), "w"), indent=1)
print(len(ins), "inputs", len(outs), "outputs")
