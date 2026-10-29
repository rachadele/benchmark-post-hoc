"""Read-only: dataset taxon, organism-part tags, audit events for datasets with sc-pipeline CTAs."""
import json, sys, time
sys.path.insert(0, sys.argv[2]); from crawlget import get
OUT = sys.argv[1]
recs = [json.loads(l) for f in ["ctas.jsonl", "ctas_extra.jsonl"] for l in open(f"{OUT}/{f}")]
ids = sorted({r["eeId"] for r in recs for c in r.get("ctas") or [] if ((c.get("protocol") or {}).get("name") or "").startswith("sc-pipeline")})
print("datasets", len(ids), flush=True)
with open(f"{OUT}/meta.jsonl", "w") as fo:
    for i, e in enumerate(ids):
        rec = {"eeId": e}
        for k, p in [("ds", f"/datasets/{e}"), ("ann", f"/datasets/{e}/annotations"), ("audit", f"/datasets/{e}/auditEvents")]:
            rec[k] = get(p).get("data"); time.sleep(0.3)
        rec["ds"] = (rec["ds"] or [{}])[0]
        rec["ann"] = [a for a in rec["ann"] or [] if a.get("objectClass") == "ExperimentTag"]
        rec["audit"] = [a for a in rec["audit"] or [] if "SingleCellDimension" in (a.get("note") or "") or "cell type factor" in (a.get("note") or "") or "ubSet" in (a.get("note") or "") or "ifferential" in (a.get("note") or "")]
        fo.write(json.dumps(rec) + "\n"); fo.flush()
        print(f"{i+1}/{len(ids)}", flush=True)
print("COMPLETE", flush=True)
