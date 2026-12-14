"""Writes manifest.json: sha256 of inputs and outputs, data_version, timestamp."""
import datetime, glob, hashlib, json, os, subprocess
D = os.path.dirname(os.path.abspath(__file__))
PIPE = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev"
W = f"{PIPE}/work/npc_rename_test"
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
inputs = [f"{W}/76/ad01b8bfb197976511079a3873776a/refs/whole_cortex.h5ad",
          f"{W}/8f/02ab809d58e12f1c8208382d6a3e57/GSE214244.1_raw.h5ad",
          *[f"{W}/dc/96fcf7c234b1aef1118cb253b65a17/GSE214244.1_{l}_cell_type.tsv" for l in ("subclass", "class", "family")],
          f"{W}/88/cbc21471a2a425eca9a5729acfd469/GSE214244.1/GSE214244.1_subclass_cell_type_heatmap_mqc.tsv",
          f"{PIPE}/assets/gemma_genes.tsv"]
commit = subprocess.run(["git", "-C", PIPE, "rev-parse", "origin/subclassmerged-default"], capture_output=True, text=True).stdout.strip()
outs = sorted(p for p in glob.glob(f"{D}/*") if os.path.isfile(p) and not p.endswith("manifest.json"))
m = {"data_version": {"census_version": "2024-07-01", "reference": "whole_cortex.h5ad from GET_CENSUS_ADATA, run npc_rename_test (test_mouse_local), 2 params.mm.json collections, subsample 500, seed 42",
                      "query": "GSE214244.1, CLASSIFY_SCVI predictions from the same run",
                      "marker_table": f"sc-annotation-pipeline-rachel-dev origin/subclassmerged-default {commit}"},
     "timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
     "inputs": {p: sha(p) for p in inputs}, "outputs": {os.path.basename(p): sha(p) for p in outs}}
json.dump(m, open(f"{D}/manifest.json", "w"), indent=1)
