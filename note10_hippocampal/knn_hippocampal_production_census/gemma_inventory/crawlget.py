"""Read-only crawl of production Gemma: list single-cell datasets and their CTAs (no cellTypeIds kept)."""
import json, os, sys, time, urllib.request, base64, gzip
H = "https://gemma.msl.ubc.ca/rest/v2"
U, P = os.environ.get("GEMMA_USERNAME"), os.environ.get("GEMMA_PASSWORD")
if not (U and P): sys.exit("GEMMA_USERNAME/GEMMA_PASSWORD not set")
AUTH = "Basic " + base64.b64encode(f"{U}:{P}".encode()).decode()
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
