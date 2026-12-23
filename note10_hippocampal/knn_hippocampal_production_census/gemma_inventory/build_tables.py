"""Build the CTA inventory TSVs from the read-only REST crawl (raw/ directory).

Usage: python3 -I build_tables.py <raw_dir> <out_dir>
"""
import json, re, sys, collections, csv, hashlib, datetime, os
RAW, OUT = sys.argv[1], sys.argv[2]
HIPPO_SUB = {"CA1-prosubiculum hippocampal neuron", "CA2-IG-FC hippocampal neuron", "CA3 hippocampal neuron",
             "dentate gyrus neuron", "subiculum-prosubiculum hippocampal neuron"}
recs = {}
for f in ["ctas.jsonl", "ctas_extra.jsonl"]:
    for l in open(f"{RAW}/{f}"):
        r = json.loads(l); recs[r["eeId"]] = r
meta = {json.loads(l)["eeId"]: json.loads(l) for l in open(f"{RAW}/meta.jsonl")}
def classifier(proto):
    if not proto.startswith("sc-pipeline"): return "author/other"
    m = re.search(r"-(knn|rf|seurat)-", proto)
    return m.group(1) if m else "rf (pre-2.1; RandomForest only in code)"
rows = []; per_ds = {}
for e, r in recs.items():
    ctas = r.get("ctas") or []
    if not any(((c.get("protocol") or {}).get("name") or "").startswith("sc-pipeline") for c in ctas): continue
    m = meta.get(e, {}); ds = m.get("ds") or {}
    org = (ds.get("taxon") or {}).get("commonName", "")
    parts = sorted({a.get("value") for a in m.get("ann", []) if a.get("category") == "organism part"})
    audit = m.get("audit", [])
    authors = [c for c in ctas if not ((c.get("protocol") or {}).get("name") or "").startswith("sc-pipeline")]
    groups = collections.defaultdict(dict)
    for c in ctas:
        p = (c.get("protocol") or {}).get("name") or ""
        if not p.startswith("sc-pipeline"): continue
        nm = c.get("name") or ""
        lvl = next((s for s in ("subclass", "class", "family") if nm.endswith("-" + s)), "single (no level suffix)")
        # created: the audit event that built a cell type factor from this CTA's name, else blank
        ev = [a["date"] for a in audit if f"Name={nm} " in (a.get("note") or "") or (a.get("note") or "").endswith(f"Name={nm}") or f"Name={nm}." in (a.get("note") or "")]
        types = {str(t["id"]): t["value"] for t in c.get("cellTypes") or []}
        counts = {types.get(k, k): v for k, v in (c.get("numberOfAssignedCellsByCellType") or {}).items()}
        groups[p][lvl] = counts
        rows.append(dict(experiment_id=e, short_name=r["shortName"], organism=org, organism_part="; ".join(parts),
                         cta_id=c["id"], cta_name=nm, level=lvl, preferred=c.get("preferred"),
                         created_audit_date=(min(ev)[:19] if ev else ""), protocol_id=(c.get("protocol") or {}).get("id"),
                         protocol=p, classifier=classifier(p), n_cells_assigned=c.get("numberOfAssignedCells"),
                         n_cell_types=len(types), author_ctas_on_dataset=len(authors)))
    for p, g in groups.items():
        fam, cls, sub = g.get("family"), g.get("class"), g.get("subclass")
        glu = (fam or {}).get("glutamatergic neuron")
        hip = (cls or {}).get("hippocampal neuron")
        hip_sub = sum(v for k, v in (sub or {}).items() if k in HIPPO_SUB) if sub else None
        frac = round(hip / glu, 3) if glu and hip is not None else ("" if not glu else 0.0)
        for row in rows:
            if row["experiment_id"] == e and row["protocol"] == p:
                row.update(glutamatergic_cells=glu if glu is not None else "", hippocampal_class_cells=hip if hip is not None else (0 if glu else ""),
                           hippocampal_subclass_sum=hip_sub if hip_sub is not None else "", hippocampal_fraction_of_glut=frac)
# non-preferred CTAs of one upload share the preferred CTA's factor-creation event date
grp_date = {}
for row in rows:
    if row["created_audit_date"]: grp_date[(row["experiment_id"], row["protocol"])] = row["created_audit_date"]
for row in rows:
    row["created_source"] = "cell type factor audit event" if row["created_audit_date"] else ""
    if not row["created_audit_date"] and (row["experiment_id"], row["protocol"]) in grp_date:
        row["created_audit_date"] = grp_date[(row["experiment_id"], row["protocol"])]; row["created_source"] = "same-upload preferred CTA event"
cols = list(rows[0].keys())
for row in rows:
    for k in ("glutamatergic_cells", "hippocampal_class_cells", "hippocampal_subclass_sum", "hippocampal_fraction_of_glut"): row.setdefault(k, "")
cols = cols + [k for k in ("glutamatergic_cells", "hippocampal_class_cells", "hippocampal_subclass_sum", "hippocampal_fraction_of_glut") if k not in cols]
rows.sort(key=lambda x: (x["classifier"] != "knn", x["protocol"], x["short_name"], x["cta_id"]))
with open(f"{OUT}/sc_pipeline_ctas.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, cols, delimiter="\t"); w.writeheader(); w.writerows(rows)
tally = collections.Counter((r["protocol"], r["classifier"]) for r in rows)
tally_ee = collections.defaultdict(set)
for r in rows: tally_ee[r["protocol"]].add(r["experiment_id"])
summary = {"n_datasets_crawled": len(recs), "n_with_singlecell_dimension": sum(1 for r in recs.values() if "ctas" in r),
           "n_datasets_with_sc_pipeline_cta": len({r["experiment_id"] for r in rows}), "n_sc_pipeline_ctas": len(rows),
           "by_protocol": {p: {"classifier": c, "ctas": n, "experiments": len(tally_ee[p])} for (p, c), n in tally.items()},
           "knn_experiments": sorted({r["short_name"] for r in rows if r["classifier"] == "knn"})}
json.dump(summary, open(f"{OUT}/summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))

# derived objects for every experiment with a kNN CTA
der = []
for e in sorted({r["experiment_id"] for r in rows if r["classifier"] == "knn"}):
    sn = recs[e]["shortName"]
    L = lambda k: json.load(open(f"{RAW}/d_{e}_{k}.json")).get("data")
    for f in L("design")["experimentalFactors"]:
        if f["category"]["value"] == "cell type":
            ev = [a for a in meta[e]["audit"] if f"Id={f['id']} " in (a.get("note") or "")]
            der.append(dict(experiment_id=e, short_name=sn, object="cell type factor", object_id=f["id"],
                detail=f"{len(f['values'])} values: " + ", ".join(v["summary"] for v in f["values"]),
                source="/datasets/{id}/design + auditEvents", note=(ev[0]["note"][:160] + " @ " + ev[0]["date"][:19]) if ev else ""))
    for k, label in [("subSets", "subset"), ("subSetGroups", "subset group"), ("analyses_differential", "differential expression analysis")]:
        d = L(k) or []
        if not d: der.append(dict(experiment_id=e, short_name=sn, object=label, object_id="none", detail="0 returned", source=f"/datasets/{{id}}/{k.replace('_','/')}", note="no subsets, so no subset-level DEA can hang off a subset id"))
        for x in d: der.append(dict(experiment_id=e, short_name=sn, object=label, object_id=x.get("id"), detail=x.get("name", ""), source=k, note=""))
    for q in L("quantitationTypes") or []:
        der.append(dict(experiment_id=e, short_name=sn, object="quantitation type", object_id=q["id"], detail=f"{q['name']} ({q['vectorType'].rsplit('.',1)[-1]})",
            source="/datasets/{id}/quantitationTypes", note="raw single-cell counts; no pseudobulk/aggregated QT present" ))
    for c in recs[e].get("clcs") or []:
        der.append(dict(experiment_id=e, short_name=sn, object="cell-level characteristic", object_id=c.get("id"),
            detail=((c.get("characteristics") or [{}])[0].get("category") or ""), source="/datasets/{id}/singleCellDimension", note="QC flag uploaded in the same run; not classifier output"))
    au = [c for c in recs[e]["ctas"] if not ((c.get("protocol") or {}).get("name") or "").startswith("sc-pipeline")]
    der.append(dict(experiment_id=e, short_name=sn, object="author CTA", object_id=",".join(str(c["id"]) for c in au) or "none", detail=f"{len(au)} non-pipeline CTAs", source="/datasets/{id}/singleCellDimension", note=""))
with open(f"{OUT}/knn_derived_objects.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, list(der[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(der)
man = {"generated": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
       "source": "https://gemma.msl.ubc.ca/rest/v2 (read-only GETs)", "data_version": "Gemma build df1b109e43926d89117e38c9921298cd17bef891 (2.0.1)",
       "raw_ingest_mtime": {fn: datetime.datetime.fromtimestamp(os.path.getmtime(f"{RAW}/{fn}"), datetime.timezone.utc).isoformat(timespec="seconds") for fn in sorted(os.listdir(RAW))},
       "sha256": {fn: hashlib.sha256(open(p, "rb").read()).hexdigest() for fn, p in [(x, f"{RAW}/{x}") for x in sorted(os.listdir(RAW))] + [(x, f"{OUT}/{x}") for x in ("sc_pipeline_ctas.tsv", "knn_derived_objects.tsv", "summary.json")]}}
json.dump(man, open(f"{OUT}/manifest.json", "w"), indent=1)
