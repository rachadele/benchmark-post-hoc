"""Find which cell-level characteristic (as a mask) makes kNN-family per (sample, cell type) counts equal Gemma's sub-assay numberOfCells.
Usage: mask_match.py <ee_id> <dir with check_state output>"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[3] / "lib"))
from bph_paths import REPO_ROOT  # noqa: E402  (config/paths.env)
import json, sys, csv
from collections import Counter
eid, d = sys.argv[1], sys.argv[2]
U = f"{REPO_ROOT}/note10_hippocampal/knn_hippocampal_production_census/gemma_upload_v2.1.3"
OLD = {"41949": 436550, "41967": 436554}[eid]
dim = json.load(open(f"{d}/{eid}.singleCellDimension.json"))["data"]
pre = json.load(open(f"{U}/pre/{eid}.singleCellDimension.json"))["data"]
ba = dim["bioAssayIds"]
rows = list(csv.DictReader(open(f"{d}/{eid}.subassay_cell_counts.tsv"), delimiter="\t"))
def counts(cta, keep):
    lab = {t["id"]: t["value"] for t in cta["cellTypes"]}
    return Counter((b, lab.get(x)) for b, x, k in zip(ba, cta["cellTypeIds"], keep) if k)
ctas = {"knn": [c for c in pre["cellTypeAssignments"] if c["id"] == OLD][0], "rf": [c for c in dim["cellTypeAssignments"] if c["preferred"]][0]}
for c in dim["cellLevelCharacteristics"]:
    lab = {t["id"]: t["value"] for t in c["characteristics"]}
    print("CLC", c["id"], c.get("name"), c["characteristics"][0].get("category"), Counter(lab.get(x) for x in c["characteristicIds"]))
    for keepval in ["false", "true"]:
        keep = [lab.get(x) == keepval for x in c["characteristicIds"]]
        for nm, cta in ctas.items():
            cc = counts(cta, keep)
            m = sum(int(r["gemma_numberOfCells"]) == cc[(int(r["source_bioassay_id"]), r["cell_type"])] for r in rows)
            if m > 20: print(f"   keep {c['id']}=={keepval} {nm}: {m}/{len(rows)} sub-assays match")
