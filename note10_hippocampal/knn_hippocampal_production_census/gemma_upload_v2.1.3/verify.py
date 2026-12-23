"""Read a dataset's single-cell state fresh from production REST and check the v2.1.3 CTAs.
Usage: verify.py <ee_id> <GSE> <outdir>. Credentials from env GEMMA_USERNAME/GEMMA_PASSWORD (never printed)."""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[3] / "lib"))
from bph_paths import REPO_ROOT  # noqa: E402  (config/paths.env)
import json, os, sys, gzip, urllib.request, base64, csv
eid, gse, out = sys.argv[1], sys.argv[2], sys.argv[3]
H = "https://gemma.msl.ubc.ca/rest/v2"
u, p = os.environ.get("GEMMA_USERNAME"), os.environ.get("GEMMA_PASSWORD")
if not (u and p): sys.exit("GEMMA_USERNAME/GEMMA_PASSWORD not set")
auth = base64.b64encode(f"{u}:{p}".encode()).decode()
def get(path):
    r = urllib.request.urlopen(urllib.request.Request(H + path, headers={"Authorization": "Basic " + auth, "Accept-Encoding": "gzip"}))
    b = r.read(); b = gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b
    return json.loads(b)
os.makedirs(out, exist_ok=True)
for r in ["singleCellDimension", "design", "subSets", "analyses/differential", "quantitationTypes"]:
    json.dump(get(f"/datasets/{eid}/{r}"), open(f"{out}/{eid}.{r.replace('/', '_')}.json", "w"))
d = json.load(open(f"{out}/{eid}.singleCellDimension.json"))["data"]
loc = {r["dataset"]: r for r in csv.DictReader(open(f"{REPO_ROOT}/note10_hippocampal/knn_hippocampal_production_census/rerun_v2.1.3/per_dataset.tsv"), delimiter="\t")}[gse]
rows = []; byname = {}
for c in sorted(d["cellTypeAssignments"], key=lambda c: c["id"]):
    lab = {str(t["id"]): t["value"] for t in c["cellTypes"]}
    cnt = {lab[k]: n for k, n in c["numberOfAssignedCellsByCellType"].items()}
    byname[c["name"].rsplit("-", 1)[1] + ("_new" if "2.1.3" in c["name"] else "_old")] = cnt
    print(c["id"], c["name"], "preferred=", c["preferred"], "protocol=", (c.get("protocol") or {}).get("id"), (c.get("protocol") or {}).get("name"), "n=", c["numberOfAssignedCells"])
    for k, n in sorted(cnt.items(), key=lambda x: -x[1]): rows.append([gse, eid, c["id"], c["name"], c["preferred"], k, n])
w = csv.writer(open(f"{out}/{eid}.cta_counts.tsv", "w"), delimiter="\t"); w.writerow(["dataset", "ee_id", "cta_id", "cta_name", "preferred", "cell_type", "n_cells"]); w.writerows(rows)
exc = byname["family_new"].get("glutamatergic neuron", 0); hip = byname["class_new"].get("hippocampal neuron", 0)
f = round(hip / exc, 3)
print(f"glutamatergic {exc} (local {loc['n_pred_excitatory']}), hippocampal class {hip} (local {loc['n_exc_hippocampal']}), frac {f} (local {loc['frac_exc_hippocampal']}) ->", "MATCH" if (str(f) == loc["frac_exc_hippocampal"] and exc == int(loc["n_pred_excitatory"]) and hip == int(loc["n_exc_hippocampal"])) else "MISMATCH")
for lvl in ["class", "subclass", "family"]:
    fn = f"{REPO_ROOT}/note10_hippocampal/knn_hippocampal_production_census/rerun_v2.1.3/results/{gse}/predicted_celltypes/{gse}_{lvl}_cell_type.tsv"
    lc = {}
    for r in csv.DictReader(open(fn), delimiter="\t"): lc[r["cell_type"]] = lc.get(r["cell_type"], 0) + 1
    print(lvl, "per-type counts equal local file:", lc == byname[lvl + "_new"])
pref = [c["id"] for c in d["cellTypeAssignments"] if c["preferred"]]; print("preferred CTAs:", pref)
des = json.load(open(f"{out}/{eid}.design.json"))["data"]
print("factors:", [(x["id"], x["name"]) for x in des["experimentalFactors"]])
print("subsets:", sorted(s["id"] for s in json.load(open(f"{out}/{eid}.subSets.json"))["data"]))
print("CLCs:", sorted(c["id"] for c in d["cellLevelCharacteristics"]), "DEA:", json.load(open(f"{out}/{eid}.analyses_differential.json"))["data"])
