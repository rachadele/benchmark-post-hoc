"""Read cell type factor, subsets, aggregated QT and per-sub-assay cell counts fresh from production Gemma,
and compare per (sample, cell type) cell counts against the preferred family CTA and the deleted kNN family CTA.
Usage: check_state.py <ee_id> <outdir>. Credentials from env GEMMA_USERNAME/GEMMA_PASSWORD (never printed)."""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[3] / "lib"))
from bph_paths import REPO_ROOT  # noqa: E402  (config/paths.env)
import json, os, sys, gzip, urllib.request, base64, csv
from collections import Counter
eid, out = sys.argv[1], sys.argv[2]
H = "https://gemma.msl.ubc.ca/rest/v2"
U = f"{REPO_ROOT}/note10_hippocampal/knn_hippocampal_production_census/gemma_upload_v2.1.3"
OLD = {"41949": 436550, "41967": 436554}[eid]
u, p = os.environ.get("GEMMA_USERNAME"), os.environ.get("GEMMA_PASSWORD")
if not (u and p): sys.exit("GEMMA_USERNAME/GEMMA_PASSWORD not set")
auth = base64.b64encode(f"{u}:{p}".encode()).decode()
def get(path):
    r = urllib.request.urlopen(urllib.request.Request(H + path, headers={"Authorization": "Basic " + auth, "Accept-Encoding": "gzip"}))
    b = r.read(); b = gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b
    return json.loads(b)
os.makedirs(out, exist_ok=True)
snap = {}
for r in ["singleCellDimension", "design", "subSets", "analyses/differential", "quantitationTypes", "samples"]:
    snap[r] = get(f"/datasets/{eid}/{r}")
    json.dump(snap[r], open(f"{out}/{eid}.{r.replace('/', '_')}.json", "w"))
sub = {}
for s in snap["subSets"]["data"]:
    sub[s["id"]] = {"subset": s, "samples": get(f"/datasets/{eid}/subSets/{s['id']}/samples")["data"]}
json.dump(sub, open(f"{out}/{eid}.subSet_samples.json", "w"))
dim = snap["singleCellDimension"]["data"]
pref = [c for c in dim["cellTypeAssignments"] if c["preferred"]]
assert len(pref) == 1, pref
def per_sample(cta, bioassay_ids):
    lab = {t["id"]: t["value"] for t in cta["cellTypes"]}
    return Counter((b, lab.get(x)) for b, x in zip(bioassay_ids, cta["cellTypeIds"]))
ba = dim["bioAssayIds"]
assert len(ba) == len(pref[0]["cellTypeIds"]), (len(ba), len(pref[0]["cellTypeIds"]))
new = per_sample(pref[0], ba)
pre = json.load(open(f"{U}/pre/{eid}.singleCellDimension.json"))["data"]
assert pre["cellIds"] == dim["cellIds"] and pre["bioAssayIds"] == ba
old = per_sample([c for c in pre["cellTypeAssignments"] if c["id"] == OLD][0], ba)
ctf = [f for f in snap["design"]["data"]["experimentalFactors"] if f["category"]["categoryUri"] == "http://www.ebi.ac.uk/efo/EFO_0000324"]
print("host build", get("/")["data"]["buildInfo"]["gitHash"][:10], "| preferred CTA", pref[0]["id"], pref[0]["name"])
print("cell type factors:", [(f["id"], f["description"][:90]) for f in ctf])
print("QTs:", [(q["id"], q["name"], q["vectorType"].rsplit(".", 1)[1], q["isPreferred"]) for q in snap["quantitationTypes"]["data"]])
print("DEAs:", snap["analyses/differential"]["data"])
rows = []; n_match_new = n_match_old = 0
for sid, v in sorted(sub.items()):
    ct = v["subset"]["characteristics"][0]["value"]
    for b in v["samples"]:
        g = b["numberOfCells"]; o = old[(b["sourceBioAssayId"], ct)]; n = new[(b["sourceBioAssayId"], ct)]
        n_match_new += g == n; n_match_old += g == o
        rows.append([eid, sid, ct, b["id"], b["sourceBioAssayId"], b["name"], g, o, n])
w = csv.writer(open(f"{out}/{eid}.subassay_cell_counts.tsv", "w"), delimiter="\t")
w.writerow(["ee_id", "subset_id", "cell_type", "sub_bioassay_id", "source_bioassay_id", "name", "gemma_numberOfCells", "knn_family_cells", "rf_family_cells"]); w.writerows(rows)
print(f"sub-assays {len(rows)}: numberOfCells equals kNN family {n_match_old}, equals RF family {n_match_new}")
print("subset cell types:", sorted(v["subset"]["characteristics"][0]["value"] for v in sub.values()))
print("RF family cell types:", sorted(t["value"] for t in pref[0]["cellTypes"]))
