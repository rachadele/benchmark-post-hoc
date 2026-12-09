#!/usr/bin/env python
"""Write assets/paper_reported_counts_hs.tsv: human query papers' final cell counts and gene floors, hand-read from
the local Zotero PDFs (zotero_pdfs/<key>/), with PDF page (1-based, pdftotext form feeds), verbatim quote and PDF sha256.
Each quote is re-checked against pdftotext output of its page; a miss prints NOT FOUND.
Run: python3 -I bin/curate_paper_counts_hs.py assets/paper_reported_counts_hs.tsv
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import csv, hashlib, re, subprocess, sys
Z = f"{paths.WORKSPACE}/zotero_pdfs"
PT = f"{paths.CONDA_ENVS}/r4.3/bin/pdftotext"
NA = "NA"
rows = [
 # study, paper, pdf, final cells, count page, count quote, scope, comparable, min_genes, floor_op, floor page, floor quote, max_mito, notes
 ("GSE157827","Lau 2020 PNAS","54NU4D6R/Lau et al. - 2020 - Single-nucleus transcriptome analysis reveals dysr.pdf",169496,9,
  "The final filtered matrix contained 169,496 nuclei and 29,171 genes.","21 PFC samples (AD and NC)","yes",200,"le",9,
  "we filtered out nuclei with ≤200 genes, ≥20,000 unique molecular identifiers, or ≥20% mitochondrial genes",20,""),
 ("GSE180670","Larochelle 2021 PNAS","5I4PC6CM/pnas.2025813118.sapp.pdf",NA,NA,"","4 samples, cultured human oligodendrocytes","no count",1000,"lt",5,
  "Cells were excluded if found to express fewer than 1,000 genes and/or fewer than 1,800–2,000 unique molecular identifiers (UMI).",25,
  "Main text (DXKX4639) and SI give no final cell count. Floor and mito cutoff are in the SI Appendix (page numbers refer to the SI PDF)."),
 ("GSE211870","Garza 2023 Sci Adv","Q92YPL78/Garza et al. - 2023 - LINE-1 retrotransposons drive human neuronal transcriptome complexity and functional diversification.pdf",NA,NA,
  "","4 samples, 5' snRNA-seq, adult PFC (3 donors)","no count",NA,"mean_minus_1sd",15,
  "For adult samples, cells were discarded if the number of detected features (nFeature_RNA) was higher than two SDs over the mean in the sample (to avoid keeping doublets) or lower than an SD below the mean in the sample (to avoid low quality cells).",10,
  "The 8,089 nuclei on p3 are the 3' set from five donors (GSE209552), not GSE211870. p21 cites GSE211870 as '5' snRNA-seq of adult samples (83)' (Gustavsson et al.), whose PDF is not in local Zotero storage."),
 ("GSE237718","Li 2025 Neuron","65U9Q3ED/Li et al. - 2025 - APOE genotype determines cell-type-specific pathological landscape of Alzheimer’s disease.pdf",343632,4,
  "After excluding low-quality nuclei and doublets, 343,632 nuclei were recovered (Figure 1B).","56 temporal cortex samples","yes",200,"lt",23,
  "Cells with fewer than 200 detected genes or with >5% mitochondrial gene content were excluded.",5,""),
 ("GSE180928.1","Lim 2022 Nat Commun","YPGTCST5/Lim et al. - 2022 - Huntington disease oligodendrocyte maturation defi.pdf",290525,8,
  "All major lineages were identiﬁed in the 290525 nuclei analyzed","cingulate cortex, caudate and nucleus accumbens pooled","no, pooled regions",NA,"",17,
  "Nuclei with percent mitochondrial reads aligning to mitochondria genes of more than 14% were excluded.",14,
  "Gemma GSE180928.1 is cingulate cortex only (12 samples); the paper gives no cingulate-only count. Human QC used CellRanger plus DropEst cell calls and no gene floor (the 200-gene floor on p17 is for mouse)."),
 ("Ling-2024","Ling 2024 Nature","DXQY26B2/Ling et al. - 2024 - A concerted neuron–astrocyte program declines in a.pdf",1217965,2,
  "RNAexpression profiles of 1,217,965 nuclei analysed from 191 donors","191 donors, BA46","yes",NA,"",10,
  "Nuclei with fewer than 400 detected genes and 100 detected transcripts were removed from the DGE matrix from this batch.",NA,
  "No dataset-wide gene floor. The 400-gene floor applies only to the batch-6 matrix used to train the cell-type classifier (p10)."),
 ("Mathys-2023","Mathys 2023 Cell","S9Z2R2SG/Mathys et al. - 2023 - Single-cell atlas reveals correlates of high cognitive function, dementia, and resilience to Alzheim.pdf",2359994,4,
  "After removal of doublets (using Scrublet) and low-quality cells, a total of 2,359,994 cells remained in the final dataset (Figure 1D).","427 participants, PFC","yes",NA,"iqr_k3",28,
  "cells were excluded from subsequent analysis if they were extreme outliers (observations outside the range [Q1 – k(Q3 – Q1),Q3 + k(Q3-Q1)], with k = 3 and Q1 and Q3 as the lower and upper quartiles) in terms of number of genes, number of unique molecular identifiers (UMIs), and percentage of mitochondrial genes.",NA,
  "Relative (IQR) gene rule, no fixed floor. Same count on p28."),
 ("GSE144136","Nagy 2020 Nat Neurosci","VYQLV2B9/Nagy et al. - 2020 - Single-nucleus transcriptomics of the prefrontal c.pdf",78886,3,
  "We assessed 78,886 nuclei from 34 brain samples","34 dlPFC samples","yes",110,"lt",15,
  "barcodes that were associated with less than 110 detected genes were removed.",NA,
  "Same count on p15 ('78,886 cells and 30,062 genes were retained'). Mito genes were removed rather than used as a filter."),
 ("GSE174332","Pineda 2024 Cell","ZBCSG823/Pineda et al. - 2024 - Single-cell dissection of the human motor and prefrontal cortices in ALS and FTLD.pdf",625973,4,
  "We report 625,973 high-quality single-nucleus profiles across 145 samples","145 samples, motor and prefrontal cortex pooled","no, pooled regions",700,"lt",24,
  "raw count matrices were prefiltered by removing barcodes containing less than 700 unique genes or greater than 20% mtRNA content.",20,
  "Gemma GSE174332 holds 66 motor cortex samples; the paper gives no per-region count and deposited data under PRJNA1073234 and Synapse, not GSE174332."),
]
ps = ("Emani 2024 Science (PsychENCODE)","VHAY2PHJ/Emani et al. - 2024 - Single-cell genomics and regulatory networks for 3.pdf",201)
ps_rows = [("CMC","CMC",502021,"519,887 505,442 502,021"),("DevBrain","DevBrain-snRNAseq",102936,"131,237 108,708 102,936"),
           ("MultiomeBrain","MultiomeBrain-DLPFC",134645,"160,439 140,361 134,645"),("PTSDBrainomics","PTSDBrainomics",198572,"226,099 200,427 198,572"),
           ("SZBDMulti-Seq","SZBDMulti-Seq",484249,"616,032 605,360 484,249"),("UCLA-ASD","UCLA-ASD",448524,"704,548 509,101 448,524"),
           ("Velmeshev-2019","Velmeshev",63635,"75,409 63,925 63,635")]
for st, row, n, q in ps_rows:
    rows.append((st, ps[0], ps[1], n, ps[2], f"Table S2: {row} {q}", "PsychENCODE cohort, uniformly reprocessed", "yes", NA, "", NA, "", NA,
                 "Table S2 columns: after initial processing and QC / after cluster-based filtering of unannotated cells / final (used here)."
                 + (" Gemma splits this cohort into Velmeshev-2019.1 and .2; the comparison sums both." if st == "Velmeshev-2019" else "")
                 + " Gene floor is only in fig. S6B (an image), so NA."))
cols = ["study","paper","pdf","paper_final_cells","count_page","count_quote","paper_scope","comparable","min_genes","gene_floor_rule",
        "floor_page","floor_quote","max_mito_pct","notes"]
txt = {}
def norm(s): return re.sub(r"\s+", " ", s).replace("- ", "-")
out = []
for r in rows:
    d = dict(zip(cols, r)); p = f"{Z}/{d['pdf']}"
    d["pdf_sha256"] = hashlib.sha256(open(p, "rb").read()).hexdigest()
    if p not in txt: txt[p] = subprocess.run([PT, "-q", p, "-"], capture_output=True, text=True).stdout.split("\f")
    for qk, pk in (("count_quote", "count_page"), ("floor_quote", "floor_page")):
        q = d[qk]
        if not q or d[pk] == NA: continue
        pdf_for = p
        if d["study"] == "GSE180670" and qk == "count_quote": continue
        page = norm(txt[pdf_for][int(d[pk]) - 1])
        qq = norm(q)
        if qk == "count_quote" and q.startswith("Table S2"):
            ok = all(x in page for x in qq.replace("Table S2: ", "").split(" ")[-3:])
        else:
            ok = qq in page
        print(d["study"], qk, "page", d[pk], "FOUND" if ok else "NOT FOUND", file=sys.stderr)
    out.append(d)
with open(sys.argv[1], "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols[:3] + ["pdf_sha256"] + cols[3:], delimiter="\t"); w.writeheader(); w.writerows(out)
