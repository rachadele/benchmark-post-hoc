#!/usr/bin/env python
"""Write assets/paper_reported_counts_mm_quotes.tsv: page and verbatim quote for each mouse paper's final cell count
in assets/paper_reported_counts.tsv (hand-curated on 2026-09-30 by a laptop session; docs/paper_extraction_provenance.md).
Re-reads the local Zotero PDFs (zotero_pdfs/<key>/) with pdftotext, checks each quote is on its page (1-based, form
feeds) and that the quoted number equals paper_final_cells in assets/paper_reported_counts.tsv. Exit 1 on any miss.
Run: python3 -I bin/curate_paper_counts_mm.py assets/paper_reported_counts_mm_quotes.tsv
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import csv, hashlib, os, re, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
Z = f"{paths.WORKSPACE}/zotero_pdfs"
PT = f"{paths.CONDA_ENVS}/r4.3/bin/pdftotext"
rows = [  # study, pdf, page, quote, value derived from the quote, derivation
 ("GSE124952", "5KS3TSSZ/Bhattacherjee et al. - 2019 - Cell type-specific transcriptional programs in mouse prefrontal cortex during adolescence and addict.pdf", 15,
  "After clustering and manual assessment of double droplets a total of 24,822 cells were retained (11,886 saline and 12,936 cocaine).", 24822, "as stated"),
 ("GSE181021.2", "6W3SI6A8/Chen et al. - 2022 - Cell type-specific mechanism of Setd1a heterozygosity in schizophrenia pathogenesis.pdf", 2,
  "(5303 cells from WT mice and 3694 cells from Setd1a+/− mice)", 8997, "5303 + 3694 (PFC)"),
 ("GSE185454", "K9TDF3JY/Burns et al. - 2022 - The HDAC inhibitor CI-994 acts as a molecular memory aid by facilitating synaptic and intracellular.pdf", 5,
  "revealing 30 distinct clusters consisting of 15,339 total nuclei", 15339, "as stated"),
 ("GSE199460.2", "Q5YR85PS/Fournier et al. - 2023 - Single-Cell Transcriptomics Identifies Brain Endothelium Inflammatory Networks in Experimental Autoi.pdf", 5,
  "our new data set featured 28,573 ECs (CTL1 = 4,457, CTL2 = 8,949, CTL3 = 7,342, EAE1 = 3,852, and EAE2 = 3,020)", 28573, "as stated"),
 ("GSE214244.1", "J6FKWZ54/Gaunt et al. - 2023 - Cytokine enrichment in deep cerebellar nuclei is contributed by multiple glial populations and linke.pdf", 3,
  "After filtering, a total of 83,332 individual transcriptomes were used in the final analysis", 83332, "as stated (EC and DCN pooled)"),
 ("GSE247339.1", "3RYVWBSY/Zhang et al. - 2024 - Thyroid hormone T4 mitigates traumatic brain injury in mice by dynamically remodeling cell type spec.pdf", 6,
  "Across 54 samples from three groups of mice at three timepoints, we sequenced 133,523 single cells that passed quality control", 133523, "as stated (both tissues pooled)"),
 ("GSE247339.2", "3RYVWBSY/Zhang et al. - 2024 - Thyroid hormone T4 mitigates traumatic brain injury in mice by dynamically remodeling cell type spec.pdf", 6,
  "Across 54 samples from three groups of mice at three timepoints, we sequenced 133,523 single cells that passed quality control", 133523, "as stated (both tissues pooled)"),
]
with open(f"{ROOT}/assets/paper_reported_counts.tsv") as f:
    cur = {r["study"]: int(r["paper_final_cells"]) for r in csv.DictReader(f, delimiter="\t")}
norm = lambda s: re.sub(r"\s+", " ", s)
txt, out, bad = {}, [], 0
for st, pdf, pg, q, val, how in rows:
    p = f"{Z}/{pdf}"
    if p not in txt: txt[p] = subprocess.run([PT, "-q", p, "-"], capture_output=True, text=True).stdout.split("\f")
    found = norm(q) in norm(txt[p][pg - 1])
    match = cur.get(st) == val
    if not (found and match): bad += 1; print("MISS", st, "quote_found" if found else "quote_missing", "value_match" if match else "value_mismatch", file=sys.stderr)
    out.append({"study": st, "pdf": pdf, "pdf_sha256": hashlib.sha256(open(p, "rb").read()).hexdigest(), "page": pg,
                "quote": q, "paper_final_cells": val, "derivation": how, "matches_paper_reported_counts": match})
with open(sys.argv[1], "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)
print(len(out), "rows,", bad, "misses", file=sys.stderr)
sys.exit(1 if bad else 0)
