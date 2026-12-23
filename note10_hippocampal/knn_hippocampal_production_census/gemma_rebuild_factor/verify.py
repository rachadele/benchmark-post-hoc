"""Verify from production Gemma that the cell type factor, subsets and preferred aggregated QT match the preferred (RF family) CTA.
Expected per sub-assay numberOfCells = RF family cells of that sample and type, minus cells in the mask CLC (value 'true').
Usage: verify.py <ee_id> <outdir>. Reads fresh (no cache); credentials from env, never printed."""
import json, os, sys, gzip, urllib.request, base64, csv
from collections import Counter
eid, out = sys.argv[1], sys.argv[2]
H = "https://gemma.msl.ubc.ca/rest/v2"
auth = base64.b64encode(f"{os.environ['GEMMA_USERNAME']}:{os.environ['GEMMA_PASSWORD']}".encode()).decode()
def get(path):
    b = urllib.request.urlopen(urllib.request.Request(H + path, headers={"Authorization": "Basic " + auth, "Accept-Encoding": "gzip"})).read()
    return json.loads(gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b)
os.makedirs(out, exist_ok=True)
S = {r: get(f"/datasets/{eid}/{r}") for r in ["singleCellDimension", "design", "subSets", "quantitationTypes", "analyses/differential"]}
for r, v in S.items(): json.dump(v, open(f"{out}/{eid}.{r.replace('/', '_')}.json", "w"))
dim = S["singleCellDimension"]["data"]; ba = dim["bioAssayIds"]
cta = [c for c in dim["cellTypeAssignments"] if c["preferred"]]; assert len(cta) == 1; cta = cta[0]
mask = [c for c in dim["cellLevelCharacteristics"] if c["characteristics"][0]["category"] == "mask"]; assert len(mask) == 1; mask = mask[0]
mlab = {t["id"]: t["value"] for t in mask["characteristics"]}
lab = {t["id"]: t["value"] for t in cta["cellTypes"]}
exp = Counter((b, lab[x]) for b, x, m in zip(ba, cta["cellTypeIds"], mask["characteristicIds"]) if mlab[m] == "false")
ctf = [f for f in S["design"]["data"]["experimentalFactors"] if f["category"]["categoryUri"] == "http://www.ebi.ac.uk/efo/EFO_0000324"]
print("build", get("/")["data"]["buildInfo"]["gitHash"][:10], "| preferred CTA", cta["id"], cta["name"], "| mask CLC", mask["id"])
print("cell type factors:", [f["id"] for f in ctf], "n values", [f["values"] if isinstance(f["values"], int) else len(f["values"]) for f in ctf])
fvterms = sorted(v["characteristics"][0]["valueUri"] if v.get("characteristics") else v.get("summary") for f in ctf for v in (f.get("values") if isinstance(f.get("values"), list) else []))
print("factor value terms == CTA terms:", fvterms == sorted(t["valueUri"] for t in cta["cellTypes"]) if fvterms else "n/a (values not expanded)")
print("QTs:", [(q["id"], q["name"], q["vectorType"].rsplit(".", 1)[1], q["isPreferred"]) for q in S["quantitationTypes"]["data"]])
print("DEAs:", S["analyses/differential"]["data"])
subs = S["subSets"]["data"]; print("subsets:", sorted(s["id"] for s in subs))
rows = []; ok = 0
for s in sorted(subs, key=lambda s: s["id"]):
    ct = s["characteristics"][0]["value"]
    for b in get(f"/datasets/{eid}/subSets/{s['id']}/samples")["data"]:
        e = exp[(b["sourceBioAssayId"], ct)]; ok += b["numberOfCells"] == e
        rows.append([eid, s["id"], ct, b["id"], b["sourceBioAssayId"], b["name"], b["numberOfCells"], e, b["numberOfCells"] == e])
w = csv.writer(open(f"{out}/{eid}.subassay_cell_counts.tsv", "w"), delimiter="\t")
w.writerow(["ee_id", "subset_id", "cell_type", "sub_bioassay_id", "source_bioassay_id", "name", "gemma_numberOfCells", "rf_family_unmasked_cells", "match"]); w.writerows(rows)
tot = Counter(); [tot.update({r[2]: r[6]}) for r in rows]
print(f"sub-assays matching RF family (unmasked): {ok}/{len(rows)}; total cells {sum(tot.values())} of {sum(exp.values())} unmasked")
print("cells per cell type:", dict(tot))
