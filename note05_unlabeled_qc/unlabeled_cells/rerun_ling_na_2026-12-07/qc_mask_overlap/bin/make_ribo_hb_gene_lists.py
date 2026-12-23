#!/usr/bin/env python
"""Build assets/ribo_hb_genes_{hs,mm}.tsv: ribosomal protein and hemoglobin genes, matched by Ensembl ID.

Run: python bin/make_ribo_hb_gene_lists.py [--outdir assets]
Source: NCBI Gene gene_info (protein-coding records of the taxon, with their Ensembl cross-reference).
Ribosomal protein genes are cytoplasmic ribosomal proteins named RPL<n>, RPS<n>, RPLP<n> or RPSA (mouse Rpl, Rps, Rplp, Rpsa),
with an optional trailing letter or number for paralogs (RPL3L, RPS4X, Rpl10l). Pseudogenes (RPL..P<n>) and lncRNAs with
RP clone names (RP11-...) are excluded because only protein-coding records are kept; the old pipeline rule
(symbol starts with RP) kept both. Hemoglobin genes are the alpha, beta, delta, epsilon, gamma, mu, theta, zeta and
embryonic chains named HBA, HBB, HBD, HBE, HBG, HBM, HBQ, HBZ (mouse Hba-, Hbb-, Hbq1) among protein-coding records; HBEGF, HBP1,
HBS1L and similar names fail the pattern. Each row keeps the NCBI symbol Gemma imports. A sidecar
ribo_hb_genes_<org>.source.json records the URL, Last-Modified header, sha256 and download time. Two requests in all.
Columns: ensembl_id, symbol, ncbi_gene_id, group (ribo or hb).
"""
import argparse, csv, datetime, gzip, hashlib, io, json, os, re, sys, time, urllib.request

ORGS = {"hs": ("Homo_sapiens", 9606), "mm": ("Mus_musculus", 10090)}
RIBO = re.compile(r"^(RP[LS]\d+[A-Z]?\d*|RPLP\d|RPSA)$", re.I)
HB_HS = re.compile(r"^HB[ABDEGMQZ]\d*$")
HB_MM = re.compile(r"^Hb[abq]-[a-z0-9]+$|^Hbq1[ab]?$")
UA = {"User-Agent": "unlabeled-cells make_ribo_hb_gene_lists.py"}

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "assets"))
a = ap.parse_args()

for org, (name, taxid) in ORGS.items():
    url = f"https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/{name}.gene_info.gz"
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r:
        raw, hdr = r.read(), r.headers
    time.sleep(1)
    hb_re = HB_HS if org == "hs" else HB_MM
    rows = []
    for d in csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(raw)), "utf-8"), delimiter="\t"):
        if d["#tax_id"] != str(taxid) or d["type_of_gene"] != "protein-coding":
            continue
        sym = d["Symbol"]
        group = "ribo" if RIBO.match(sym) else "hb" if hb_re.match(sym) else None
        if group is None:
            continue
        ens = [x.split(":", 1)[1] for x in d["dbXrefs"].split("|") if x.startswith("Ensembl:")]
        if not ens:
            print(f"{org}: {sym} has no Ensembl cross-reference, skipped", file=sys.stderr)
            continue
        rows.append({"ensembl_id": ens[0], "symbol": sym, "ncbi_gene_id": d["GeneID"], "group": group})
    rows.sort(key=lambda r: (r["group"], r["symbol"]))
    out = os.path.join(a.outdir, f"ribo_hb_genes_{org}.tsv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    counts = {g: sum(r["group"] == g for r in rows) for g in ("ribo", "hb")}
    with open(os.path.join(a.outdir, f"ribo_hb_genes_{org}.source.json"), "w") as f:
        json.dump({"ncbi_url": url, "ncbi_last_modified": hdr.get("Last-Modified"), "ncbi_sha256": hashlib.sha256(raw).hexdigest(),
                   "downloaded": datetime.datetime.now().isoformat(timespec="seconds"), "counts": counts}, f, indent=1)
    print(f"{org}: {counts} -> {out}")
