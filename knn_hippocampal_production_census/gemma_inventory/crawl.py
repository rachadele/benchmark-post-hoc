"""Read-only crawl of production Gemma: list single-cell datasets and their CTAs (no cellTypeIds kept)."""
import json, os, sys, time, urllib.request, base64, gzip
H = "https://gemma.msl.ubc.ca/rest/v2"
U, P = os.environ.get("GEMMA_USERNAME"), os.environ.get("GEMMA_PASSWORD")
if not (U and P): sys.exit("GEMMA_USERNAME/GEMMA_PASSWORD not set")
AUTH = "Basic " + base64.b64encode(f"{U}:{P}".encode()).decode()
OUT = sys.argv[1]
def get(path, tries=3):
    for i in range(tries):
        try:
            r = urllib.request.Request(H + path, headers={"Authorization": AUTH, "Accept-Encoding": "gzip"})
            with urllib.request.urlopen(r, timeout=600) as f:
                b = f.read()
                if f.headers.get("Content-Encoding") == "gzip": b = gzip.decompress(b)
                return json.loads(b)
        except urllib.error.HTTPError as e:
            try: return json.loads(e.read())
            except Exception: return {"error": {"code": e.code}}
        except Exception as e:
            print("retry", path, e, flush=True); time.sleep(10 * (i + 1))
    return {"error": {"message": "failed"}}
ds = []
off = 0
while True:
    d = get(f"/datasets?filter=numberOfCells%20%3E%3D%200&limit=100&offset={off}")
    ds += d["data"]; off += 100
    if off >= d["totalElements"]: break
    time.sleep(0.5)
json.dump(ds, open(f"{OUT}/datasets.json", "w"))
print("datasets", len(ds), flush=True)
with open(f"{OUT}/ctas.jsonl", "w") as fo:
    for i, e in enumerate(ds):
        r = get(f"/datasets/{e['id']}/singleCellDimension?exclude=cellIds")
        d = r.get("data")
        rec = {"eeId": e["id"], "shortName": e.get("shortName"), "error": r.get("error")}
        if d:
            rec["numberOfCells"] = d.get("numberOfCells")
            rec["ctas"] = [{k: v for k, v in c.items() if k != "cellTypeIds"} for c in d.get("cellTypeAssignments") or []]
            rec["clcs"] = [{k: v for k, v in c.items() if k not in ("valueIds", "indices")} for c in d.get("cellLevelCharacteristics") or []]
        fo.write(json.dumps(rec) + "\n"); fo.flush()
        print(f"{i+1}/{len(ds)} {e.get('shortName')} ctas={len(rec.get('ctas') or [])}", flush=True)
        time.sleep(0.5)
print("COMPLETE", flush=True)
