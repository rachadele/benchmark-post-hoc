#!/usr/bin/env python
"""Write assets/paper_qc_thresholds.tsv: every QC threshold each human and mouse query paper states, one row per
threshold, hand-read from the local Zotero PDFs (zotero_pdfs/<key>/) with PDF page (1-based, pdftotext form feeds),
verbatim quote and PDF sha256. Each quote is re-checked against pdftotext output of its page (exit 1 on a miss).
metric: genes, umi, mito (% counts), ribo, doublet, ambient, cell_calling, other.
op: lt/le/gt/ge with value; lt_mean_minus_k_sd / gt_mean_plus_k_sd (k = value, per sample over all barcodes);
iqr_outlier (outside [Q1 - k IQR, Q3 + k IQR], k = value, per sample); gt_top_pct (top value % per sample); none.
computable: yes if it can be evaluated from Gemma count matrices; otherwise the reason.
Run: python3 -I bin/curate_paper_thresholds.py assets/paper_qc_thresholds.tsv
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import csv, hashlib, re, subprocess, sys
Z = f"{paths.WORKSPACE}/zotero_pdfs"
PT = f"{paths.CONDA_ENVS}/r4.3/bin/pdftotext"
PDF = {
 "lau": "54NU4D6R/Lau et al. - 2020 - Single-nucleus transcriptome analysis reveals dysr.pdf",
 "laro_si": "5I4PC6CM/pnas.2025813118.sapp.pdf",
 "garza": "Q92YPL78/Garza et al. - 2023 - LINE-1 retrotransposons drive human neuronal transcriptome complexity and functional diversification.pdf",
 "li": "65U9Q3ED/Li et al. - 2025 - APOE genotype determines cell-type-specific pathological landscape of Alzheimer’s disease.pdf",
 "lim": "YPGTCST5/Lim et al. - 2022 - Huntington disease oligodendrocyte maturation defi.pdf",
 "ling": "DXQY26B2/Ling et al. - 2024 - A concerted neuron–astrocyte program declines in a.pdf",
 "mathys": "S9Z2R2SG/Mathys et al. - 2023 - Single-cell atlas reveals correlates of high cognitive function, dementia, and resilience to Alzheim.pdf",
 "nagy": "VYQLV2B9/Nagy et al. - 2020 - Single-nucleus transcriptomics of the prefrontal c.pdf",
 "pineda": "ZBCSG823/Pineda et al. - 2024 - Single-cell dissection of the human motor and prefrontal cortices in ALS and FTLD.pdf",
 "emani": "VHAY2PHJ/Emani et al. - 2024 - Single-cell genomics and regulatory networks for 3.pdf",
 "bhatt": "5KS3TSSZ/Bhattacherjee et al. - 2019 - Cell type-specific transcriptional programs in mouse prefrontal cortex during adolescence and addict.pdf",
 "chen": "6W3SI6A8/Chen et al. - 2022 - Cell type-specific mechanism of Setd1a heterozygosity in schizophrenia pathogenesis.pdf",
 "burns": "K9TDF3JY/Burns et al. - 2022 - The HDAC inhibitor CI-994 acts as a molecular memory aid by facilitating synaptic and intracellular.pdf",
 "fournier": "Q5YR85PS/Fournier et al. - 2023 - Single-Cell Transcriptomics Identifies Brain Endothelium Inflammatory Networks in Experimental Autoi.pdf",
 "gaunt": "J6FKWZ54/Gaunt et al. - 2023 - Cytokine enrichment in deep cerebellar nuclei is contributed by multiple glial populations and linke.pdf",
 "zhang": "3RYVWBSY/Zhang et al. - 2024 - Thyroid hormone T4 mitigates traumatic brain injury in mice by dynamically remodeling cell type spec.pdf",
}
Y = "yes"
HS, MM = "homo_sapiens", "mus_musculus"
q_lau = "we filtered out nuclei with ≤200 genes, ≥20,000 unique molecular identifiers, or ≥20% mitochondrial genes"
q_laro_m = "Cells found to express more than 25% mitochondrial genes were removed from analysis"
q_laro_g = "Cells were excluded if found to express fewer than 1,000 genes and/or fewer than 1,800–2,000 unique molecular identifiers (UMI)."
q_garza_m = "cells were filtered out if the percentage of mitochondrial content was over 10% (perc_mitochondrial)."
q_garza_g = "cells were discarded if the number of detected features (nFeature_RNA) was higher than two SDs over the mean in the sample (to avoid keeping doublets) or lower than an SD below the mean in the sample"
q_li = "Cells with fewer than 200 detected genes or with >5% mitochondrial gene content were excluded."
q_li_d = "Ambient RNA contamination and doublets were computationally assessed using DecontX and DoubletFinder, respectively."
q_lim_m = "Nuclei with percent mitochondrial reads aligning to mitochondria genes of more than 14% were excluded."
q_lim_c = "we ﬁrst used the combined quality calls from the CellRanger algorithm as well as the DropEst algorithm."
q_lim_e = "Nuclei with percent exonic reads from all reads in the range of less 75% were included."
q_lim_a = "calling decontX() function with default parameters"
q_ling_a = "Ambient/ background RNA was removed from digital gene expression (DGE) matrices using CellBender"
q_ling_d = "Clusters expressing markers of more than one cell type were determined to be heterotypic doublets"
q_mathys = "with k = 3 and Q1 and Q3 as the lower and upper quartiles) in terms of number of genes, number of unique molecular identifiers (UMIs), and percentage of mitochondrial genes."
q_mathys_d = "we called doublets using Scrublet75 and flagged and removed cells that were labeled as doublets"
q_nagy_g = "barcodes that were associated with less than 110 detected genes were removed."
q_nagy_u = "the top 0.5 % of barcodes were also excluded as most likely being multiplets"
q_nagy_o = "only the barcodes with a high probability (> 0.95) of belonging to either the putative “non-neuronal” or putative “neuronal” distributions"
q_pineda = "raw count matrices were prefiltered by removing barcodes containing less than 700 unique genes or greater than 20% mtRNA content."
q_pineda_o = "Further per-cluster filtering was performed by iteratively removing cells with abnormally low or high RNA content"
q_emani = "After filtering cells based on the lower bounds shown in fig. S6B"
q_bhatt_m = "have a potential mitochondria contamination (>10% of their total transcripts from mitochondrial transcriptome)"
q_bhatt_x = "cells expressing more than the 99th percentile of the number of genes, 4766 genes) were removed."
q_bhatt_g = "we decided to ﬁlter cells using ≥800 genes/cell for nonneuronal cells, and ≥1,500 genes/cells for neuronal cells."
q_bhatt_d = "After clustering and manual assessment of double droplets a total of 24,822 cells were retained"
q_chen = "filtered out cells expressing less than 800 genes or having more than 10% of their transcriptome coming from mitochondrial genes."
q_burns = "DoubletFinder (89) was used to ﬁnd and remove doublets"
q_fournier = "After the removal of cells with high mitochondrial gene content (>25%) and containing less than 750 genes (or more than 5,500)"
q_gaunt_m = "Barcodes with > 5% mitochondrial RNA were removed."
q_gaunt_c = "Clusters of droplets with very low counts and numbers of features as well as a relatively high percentage of mitochondrial RNA, representing low-quality cells and/or ambient RNA, were removed."
q_gaunt_d = "DoubletFinder v2.0.3 [105] was used to label droplets that may contain multiplets"
q_zhang_c = "Single cells were identified from background noise using a threshold of at least 200 genes and 300 transcripts."
q_zhang_q = "cells containing gene numbers between 200 and 3000, and that had mitochondrial gene content of <15 % were used for analysis."
NODBL = "no: authors' doublet calls are not in Gemma; pipeline Scrublet (qc_counts predicted_doublet) reported instead where available"
rows = [
 # organism, study, paper key, page, quote, metric, op, value, computable, note
 (HS,"GSE157827","lau",9,q_lau,"genes","le",200,Y,""),
 (HS,"GSE157827","lau",9,q_lau,"umi","ge",20000,Y,""),
 (HS,"GSE157827","lau",9,q_lau,"mito","ge",20,Y,""),
 (HS,"GSE180670","laro_si",5,q_laro_m,"mito","gt",25,Y,"SI Appendix"),
 (HS,"GSE180670","laro_si",5,q_laro_g,"genes","lt",1000,Y,"SI Appendix"),
 (HS,"GSE180670","laro_si",5,q_laro_g,"umi","lt",1800,Y,"paper gives 1,800-2,000; lower bound used"),
 (HS,"GSE211870","garza",15,q_garza_m,"mito","gt",10,Y,""),
 (HS,"GSE211870","garza",15,q_garza_g,"genes","lt_mean_minus_k_sd",1,Y,"mean and SD over all barcodes on disk per sample"),
 (HS,"GSE211870","garza",15,q_garza_g,"genes","gt_mean_plus_k_sd",2,Y,"mean and SD over all barcodes on disk per sample"),
 (HS,"GSE237718","li",23,q_li,"genes","lt",200,Y,""),
 (HS,"GSE237718","li",23,q_li,"mito","gt",5,Y,""),
 (HS,"GSE237718","li",23,q_li_d,"doublet","none","",NODBL,"DoubletFinder"),
 (HS,"GSE237718","li",23,q_li_d,"ambient","none","","no: DecontX contamination scores not in Gemma",""),
 (HS,"GSE180928.1","lim",17,q_lim_m,"mito","gt",14,Y,""),
 (HS,"GSE180928.1","lim",17,q_lim_c,"cell_calling","none","","no: CellRanger plus DropEst cell calls not in Gemma",""),
 (HS,"GSE180928.1","lim",17,q_lim_e,"other","none","","no: exonic read fraction needs reads",""),
 (HS,"GSE180928.1","lim",17,q_lim_a,"ambient","none","","no: decontX not in Gemma",""),
 (HS,"Ling-2024","ling",9,q_ling_a,"ambient","none","","no: CellBender output not in Gemma",""),
 (HS,"Ling-2024","ling",10,q_ling_d,"doublet","none","","no: cluster-based doublet removal and Dropulation donor calls not in Gemma",""),
 (HS,"Mathys-2023","mathys",28,q_mathys,"genes","iqr_outlier",3,Y,"applied per sample"),
 (HS,"Mathys-2023","mathys",28,q_mathys,"umi","iqr_outlier",3,Y,"applied per sample"),
 (HS,"Mathys-2023","mathys",28,q_mathys,"mito","iqr_outlier",3,Y,"applied per sample"),
 (HS,"Mathys-2023","mathys",28,q_mathys_d,"doublet","none","",NODBL,"Scrublet (authors' own run)"),
 (HS,"GSE144136","nagy",15,q_nagy_g,"genes","lt",110,Y,""),
 (HS,"GSE144136","nagy",15,q_nagy_u,"umi","gt_top_pct",0.5,Y,"paper uses the whole dataset; applied per sample"),
 (HS,"GSE144136","nagy",15,q_nagy_o,"other","none","","no: mixture-model fit on nUMI not reproduced",""),
 (HS,"GSE174332","pineda",24,q_pineda,"genes","lt",700,Y,""),
 (HS,"GSE174332","pineda",24,q_pineda,"mito","gt",20,Y,""),
 (HS,"GSE174332","pineda",24,q_pineda_o,"other","none","","no: per-cluster ACTIONet filtering",""),
 (HS,"PsychENCODE","emani",15,q_emani,"other","none","","no: thresholds only in fig. S6B (image)","CMC, DevBrain, MultiomeBrain, PTSDBrainomics, SZBDMulti-Seq, UCLA-ASD, Velmeshev-2019.1/.2"),
 (MM,"GSE124952","bhatt",15,q_bhatt_m,"mito","gt",10,Y,""),
 (MM,"GSE124952","bhatt",15,q_bhatt_x,"genes","gt",4766,Y,""),
 (MM,"GSE124952","bhatt",15,q_bhatt_g,"genes","lt",800,Y,"800 applies to non-neuronal cells, 1,500 to neurons; cell class is unknown for unlabeled cells, so the lower floor is used for all"),
 (MM,"GSE124952","bhatt",15,q_bhatt_d,"doublet","none","",NODBL,"manual, after clustering"),
 (MM,"GSE181021.2","chen",15,q_chen,"genes","lt",800,Y,""),
 (MM,"GSE181021.2","chen",15,q_chen,"mito","gt",10,Y,""),
 (MM,"GSE185454","burns",11,q_burns,"doublet","none","",NODBL,"DoubletFinder; no numeric threshold stated"),
 (MM,"GSE199460.2","fournier",3,q_fournier,"mito","gt",25,Y,""),
 (MM,"GSE199460.2","fournier",3,q_fournier,"genes","lt",750,Y,""),
 (MM,"GSE199460.2","fournier",3,q_fournier,"genes","gt",5500,Y,""),
 (MM,"GSE214244.1","gaunt",20,q_gaunt_m,"mito","gt",5,Y,""),
 (MM,"GSE214244.1","gaunt",20,q_gaunt_c,"other","none","","no: cluster-level removal",""),
 (MM,"GSE214244.1","gaunt",20,q_gaunt_d,"doublet","none","",NODBL,"DoubletFinder v2.0.3"),
]
for st in ("GSE247339.1", "GSE247339.2"):
    rows += [(MM,st,"zhang",4,q_zhang_c,"genes","lt",200,Y,""), (MM,st,"zhang",4,q_zhang_c,"umi","lt",300,Y,""),
             (MM,st,"zhang",4,q_zhang_q,"genes","gt",3000,Y,""),
             (MM,st,"zhang",4,q_zhang_q,"mito","ge",15,Y,"Gemma has only mt-Rnr1/2 of chrM for this study, so % mito differs from the paper's")]
cols = ["organism","study","paper_key","pdf","pdf_sha256","page","quote","metric","op","value","computable","note"]
norm = lambda s: re.sub(r"\s+", " ", s)
txt, out, bad = {}, [], 0
for r in rows:
    org, st, k, pg, q, met, op, val, comp, note = r
    p = f"{Z}/{PDF[k]}"
    if p not in txt: txt[p] = subprocess.run([PT, "-q", p, "-"], capture_output=True, text=True).stdout.split("\f")
    ok = norm(q) in norm(txt[p][pg - 1]).replace("- ", "-") or norm(q) in norm(txt[p][pg - 1])
    if not ok: bad += 1; print("NOT FOUND", st, met, pg, file=sys.stderr)
    out.append(dict(zip(cols, [org, st, k, PDF[k], hashlib.sha256(open(p, "rb").read()).hexdigest(), pg, q, met, op, val, comp, note])))
with open(sys.argv[1], "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(out)
print(len(out), "rows,", bad, "quotes not found", file=sys.stderr)
sys.exit(1 if bad else 0)
