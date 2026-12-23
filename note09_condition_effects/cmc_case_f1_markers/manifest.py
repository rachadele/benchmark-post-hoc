"""Write manifest.json: sha256, size and modification time of every output and script, plus input hashes."""
import datetime, hashlib, json
from pathlib import Path
HERE = Path(__file__).resolve().parent
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
ts = lambda p: datetime.datetime.fromtimestamp(p.stat().st_mtime).isoformat(timespec="seconds")
files = {p.name: dict(sha256=sha(p), bytes=p.stat().st_size, modified=ts(p)) for p in sorted(HERE.iterdir())
         if p.is_file() and p.name not in ("manifest.json",) and not p.name.endswith(".log")}
fs = Path(__file__).resolve().parents[2]/"figstyle.py"
m = dict(created=datetime.datetime.now().isoformat(timespec="seconds"),
         data_version="CELLxGENE Census 2024-07-01 whole_cortex ref_500 reference; Gemma CMC h5ads (get_gemma_data.nf/all_homo_sapiens_samples); "
                      "predictions relabel-author-markers-2026-11-20 via ../cmc_case_f1/cells.parquet",
         inputs=json.load(open(HERE/"inputs.json")) | {str(fs): sha(fs)}, files=files)
json.dump(m, open(HERE/"manifest.json", "w"), indent=1); print(len(files), "files")
