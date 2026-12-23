"""Marker-based draft mapping of author excitatory clusters to benchmark subclasses.

Uses only markers the authors reported (cluster-name genes, paper text). No whole-transcriptome similarity.

Step 1: detection fraction (counts > 0) of CCN2 (CTGF), SEMA3E and NXPH4 per excitatory subclass in the Census
        2024-07-01 ref_500 references (pooled cells). These genes are absent from ../gse144136_labels/markers_reference.tsv.
Step 2: the same genes in the GSE180928.1 author clusters (Gemma h5ads), per sample (>= 3 cells), then the mean.
Step 3: assemble mapping_draft.tsv from the curated per-cluster entries below (markers, sources, citations,
        proposed labels), pulling every number from ../gse144136_labels/markers_reference.tsv,
        ../gse144136_labels/markers_gse144136_mean_over_samples.tsv, ../relabel_marker_check/<study>/markers_mean_over_samples.tsv,
        and the step 1-2 outputs; current labels are read from annotation-benchmark/meta (read only).

Run: $CONDA_ENVS/scanpyenv/bin/python relabel_author_markers.py
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import glob, os, json, hashlib, datetime
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

OUT = os.path.dirname(os.path.abspath(__file__))
BPH = os.path.dirname(os.path.dirname(OUT))
META = f"{WORKSPACE}/annotation-benchmark/meta"
REFDIR = (f"{WORKSPACE}/eval-references/2024-07-01/homo_sapiens/dataset_id/SCT/gap_false/"
          "ref_500/refs/scvi_integrated")
REFS = {
    "SEA-AD DLPFC (Census, ref_500)": "Whole_Taxonomy_-_DLPFC:_Seattle_Alzheimer_s_Disease_Atlas_SEA-AD.h5ad",
    "SEA-AD MTG (Census, ref_500)": "Whole_Taxonomy_-_MTG:_Seattle_Alzheimer_s_Disease_Atlas_SEA-AD.h5ad",
    "whole cortex (Census, ref_500)": "whole_cortex.h5ad",
}
Q_DIR = f"{WORKSPACE}/get_gemma_data.nf/all_homo_sapiens_samples/h5ad/GSE180928.1"
GENES = ["CCN2", "SEMA3E", "NXPH4"]
ALIAS = {"CCN2": ["CTGF"]}
MIN_CELLS = 3
REF_MARKERS = os.path.join(BPH, "fig3_author_labels/gse144136_labels", "markers_reference.tsv")
Q144 = os.path.join(BPH, "fig3_author_labels/gse144136_labels", "markers_gse144136_mean_over_samples.tsv")
QCHK = {s: os.path.join(BPH, "fig3_author_labels/relabel_marker_check", s, "markers_mean_over_samples.tsv")
        for s in ["GSE174332", "GSE180928.1"]}
RELABEL = {
    "GSE144136": f"{META}/relabel_homo_sapiens/GSE144136_relabel.tsv",
    "GSE174332": f"{META}/relabel_homo_sapiens/GSE174332_relabel.tsv",
    "GSE180928.1": f"{META}/relabel_homo_sapiens/GSE180928.1_relabel.tsv",
    "GSE152715.2": f"{META}/relabel_mmus_developmental/GSE152715.2_relabel.tsv",
}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def resolve(names):
    names = pd.Index([str(x) for x in names])
    pos = {}
    for g in GENES:
        for n in [g] + ALIAS.get(g, []):
            hit = np.where(names == n)[0]
            if len(hit):
                pos[g] = int(hit[0]); break
    return pos


# ---- step 1: reference detection of genes missing from markers_reference.tsv
rows = []
for name, fn in REFS.items():
    a = ad.read_h5ad(os.path.join(REFDIR, fn))
    a = a[a.obs.family == "Glutamatergic"]
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    pos = resolve(a.var.feature_name)
    gs = [g for g in GENES if g in pos]
    C = X[:, [pos[g] for g in gs]].toarray()
    for sc in sorted(a.obs.subclass.astype(str).unique()):
        idx = np.where(a.obs.subclass.astype(str).values == sc)[0]
        for g, f in zip(gs, (C[idx] > 0).mean(0)):
            rows.append(dict(reference=name, subclass=sc, n_cells=len(idx), marker=g, frac_gt0=f))
ref_extra = pd.DataFrame(rows)
ref_extra.to_csv(os.path.join(OUT, "markers_reference_extra.tsv"), sep="\t", index=False, float_format="%.4f")

# ---- step 2: same genes in GSE180928.1 clusters, per sample then mean
qrows = []
qfiles = sorted(glob.glob(os.path.join(Q_DIR, "*.h5ad")))
for p in qfiles:
    a = ad.read_h5ad(p)
    sid = str(a.obs.sample_id.iloc[0])
    ct = a.obs.cell_type.astype(str).values
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    pos = resolve(a.var.feature_name)
    gs = [g for g in GENES if g in pos]
    C = X[:, [pos[g] for g in gs]].toarray()
    for cl in np.unique(ct):
        idx = np.where(ct == cl)[0]
        if len(idx) < MIN_CELLS:
            continue
        for g, f in zip(gs, (C[idx] > 0).mean(0)):
            qrows.append(dict(sample_id=sid, cluster=cl, n_cells=len(idx), marker=g, frac_gt0=f))
q_extra = (pd.DataFrame(qrows).groupby(["cluster", "marker"])
           .agg(n_samples=("sample_id", "nunique"), frac_gt0=("frac_gt0", "mean")).reset_index())
q_extra.to_csv(os.path.join(OUT, "markers_GSE180928.1_extra_mean_over_samples.tsv"), sep="\t", index=False,
               float_format="%.4f")

# ---- step 3: assemble mapping
ref = pd.concat([pd.read_csv(REF_MARKERS, sep="\t")[["reference", "subclass", "marker", "frac_gt0"]],
                 ref_extra[["reference", "subclass", "marker", "frac_gt0"]]])
AUTH = "SEA-AD MTG (author release, no dementia)"
MTG = "SEA-AD MTG (Census, ref_500)"
q = {"GSE144136": pd.read_csv(Q144, sep="\t")[["cluster", "marker", "frac_gt0"]],
     "GSE174332": pd.read_csv(QCHK["GSE174332"], sep="\t")[["cluster", "marker", "frac_gt0"]],
     "GSE180928.1": pd.concat([pd.read_csv(QCHK["GSE180928.1"], sep="\t")[["cluster", "marker", "frac_gt0"]],
                               q_extra[["cluster", "marker", "frac_gt0"]]])}


def rfrac(refname, gene, subs):
    r = ref[(ref.reference == refname) & (ref.marker == gene)].set_index("subclass").frac_gt0
    return ", ".join(f"{s} {100 * r[s]:.0f}%" for s in subs if s in r.index)


def qfrac(study, cluster, genes):
    d = q[study]
    d = d[d.cluster == cluster].set_index("marker").frac_gt0
    return ", ".join(f"{g} {100 * d[g]:.0f}%" for g in genes if g in d.index)


def current(study, cluster):
    r = pd.read_csv(RELABEL[study], sep="\t")
    hit = r.index[r.cell_type == cluster]
    if not len(hit):
        return "absent"
    i = hit[0]
    return f"{r.subclass[i]} ({os.path.basename(RELABEL[study])}:{i + 2})"


DEEP = ["L5 IT", "L6 IT", "L5 ET", "L5/6 NP", "L6 CT", "L6b"]
ALLX = ["L2/3 IT", "L4 IT", "L5 IT", "L6 IT", "L6 IT Car3", "L5 ET", "L5/6 NP", "L6 CT", "L6b"]
CENS = ["L2/3-6 IT", "L5 ET", "L5/6 NP", "L6 CT", "L6b"]
NAGY_SRC = ("cluster name; Nagy et al. bioRxiv 10.1101/384479 v2 (Zotero VYQLV2B9; published PDF not local, "
            "Nat Neurosci 10.1038/s41593-020-0621-y paywalled; OA copy RIKA84RN is the abstract page only), "
            "Results 'Refining cell types' and Fig. 2b legend (PDF p. 4, 12); Methods layer-marker list (p. 16)")
HODGE = "10.1038/s41586-019-1506-7"
YAO = "10.1016/j.cell.2021.04.021"
BAKKEN = "10.1038/s41586-021-03465-8"
NAGY = "10.1101/384479"

E = []  # one dict per cluster; numbers filled from disk


def add(**k):
    E.append(k)


# --- GSE144136 (Nagy et al. 2020)
add(study="GSE144136", cluster="Ex_1_L5_6",
    author_markers="L5-6 (name); TLE4, TOX, HTR2C (prominent in Ex1 alone), PCP4",
    source=NAGY_SRC,
    reference_evidence=lambda: (f"HTR2C {rfrac(AUTH, 'HTR2C', ALLX)}; query HTR2C/TLE4/PCP4 "
                                f"{qfrac('GSE144136', 'Ex_1_L5_6', ['HTR2C', 'TLE4', 'PCP4'])}"),
    marker_source_doi=f"{NAGY}; {HODGE}",
    marker_source_location=("Nagy Methods PDF p. 16: 'L5: KCNK2, SULF2, PCP4, HTR2C, FEZF2'. No published human "
                            "taxonomy names HTR2C as the NP marker in the local PDFs (Hodge 2019 text read via PMC, "
                            "HTR2C not found)"),
    proposed_label="Glutamatergic",
    reasoning=("HTR2C points to NP by detection (SEA-AD L5/6 NP 99%, L5 ET 67%, others <=40%), but we found no "
               "published source defining HTR2C as an NP marker, so we fall back to the coarse label; L5/6 NP once "
               "a citation is found (strongest candidate in this table)"))
add(study="GSE144136", cluster="Ex_2_L5",
    author_markers="L5 (name); PCP4 (layer V)",
    source=NAGY_SRC,
    reference_evidence=lambda: (f"PCP4 {rfrac(AUTH, 'PCP4', ALLX)}; query FEZF2/POU3F1 "
                                f"{qfrac('GSE144136', 'Ex_2_L5', ['FEZF2', 'POU3F1', 'PCP4', 'RORB'])}"),
    marker_source_doi=NAGY,
    marker_source_location="Nagy Results PDF p. 4: 'PCP4, which is also layer V specific, was present in Ex1-3, Ex7, and Ex9'",
    proposed_label="Glutamatergic",
    reasoning=("PCP4 is a layer marker, not a subclass marker (SEA-AD L5 ET 75%, L5/6 NP 70%, L5 IT 34%); no "
               "author-reported ET marker, so no specific subclass; current L5 ET is not supported"))
add(study="GSE144136", cluster="Ex_4_L_6",
    author_markers="L6 (name); TLE4 (layer VI)",
    source=NAGY_SRC,
    reference_evidence=lambda: (f"TLE4 {rfrac(AUTH, 'TLE4', ALLX)}; query "
                                f"{qfrac('GSE144136', 'Ex_4_L_6', ['TLE4', 'THEMIS', 'FOXP2', 'SYT6'])}"),
    marker_source_doi=f"{NAGY}; {YAO}",
    marker_source_location=("Nagy Results PDF p. 4: 'Ex1, Ex4, and Ex7-9 had high expression of TLE4 (layer VI "
                            "specific)'; Yao 2021 Results p. 3227 (PDF p. 7): 'Tle4 and Foxp2 for CT/NP/L6b types' (mouse)"),
    proposed_label="Glutamatergic",
    reasoning=("TLE4 marks L6 but is detected in every subclass (SEA-AD 56-100%), including L6 IT; one layer "
               "marker cannot separate IT from CT, so coarse label; current L6 CT is not supported by author markers"))
add(study="GSE144136", cluster="Ex_5_L5",
    author_markers="L5 (name only; Ex5 not named in the layer-marker text)",
    source=NAGY_SRC,
    reference_evidence=lambda: f"no author marker; query {qfrac('GSE144136', 'Ex_5_L5', ['PCP4', 'FEZF2', 'POU3F1'])}",
    marker_source_doi="none",
    marker_source_location="no marker reported for Ex5",
    proposed_label="Glutamatergic",
    reasoning="layer name only; L5 holds IT, ET and NP subclasses, so no specific label; current L5 ET is not supported")
add(study="GSE144136", cluster="Ex_8_L5_6",
    author_markers="L5-6 (name); TLE4, TOX",
    source=NAGY_SRC,
    reference_evidence=lambda: (f"TOX {rfrac(AUTH, 'TOX', ALLX)}; query "
                                f"{qfrac('GSE144136', 'Ex_8_L5_6', ['TLE4', 'TOX', 'HTR2C'])}"),
    marker_source_doi=NAGY,
    marker_source_location="Nagy Results PDF p. 4: 'Ex1, Ex8, and Ex9 showed concurrent expression of layer V/VI markers such as TOX'",
    proposed_label="Glutamatergic",
    reasoning=("TLE4 and TOX are layer markers present in IT and non-IT subclasses (TOX SEA-AD 41-100%); HTR2C "
               "not reported for Ex8, so the current L5/6 NP has no author-marker support"))
add(study="GSE144136", cluster="Ex_9_L5_6",
    author_markers="L5-6 (name); TLE4, TOX, PCP4",
    source=NAGY_SRC,
    reference_evidence=lambda: (f"PCP4 {rfrac(AUTH, 'PCP4', ALLX)}; query "
                                f"{qfrac('GSE144136', 'Ex_9_L5_6', ['TLE4', 'TOX', 'PCP4', 'HTR2C', 'POU3F1'])}"),
    marker_source_doi=NAGY,
    marker_source_location="Nagy Results PDF p. 4 (TLE4, TOX, PCP4 sentences)",
    proposed_label="Glutamatergic",
    reasoning=("layer markers only; no subclass marker reported (HTR2C was 'prominent in Ex1 alone'), so the "
               "current L5/6 NP is not supported"))
add(study="GSE144136", cluster="OPCs_1",
    author_markers="OPC (name); OPC markers PTGDS, PDGFRA, PCDH15, OLIG2, OLIG1",
    source=NAGY_SRC.replace("Results 'Refining cell types' and Fig. 2b legend (PDF p. 4, 12)",
                            "Results 'Oligodendrocyte cell lineage' and Fig. 2e (PDF p. 4)"),
    reference_evidence=lambda: "not computed (non-neuronal; outside the excitatory marker panel)",
    marker_source_doi=NAGY,
    marker_source_location=("Nagy Results PDF p. 4: 'two that we classified as OPCs (Fig 2e)'; pseudotime places "
                            "OPC1 after OPC2 and before Oligos"),
    proposed_label="OPC",
    reasoning=("authors call it OPC and list OPC markers; the current Oligodendrocyte is a mismatch with the "
               "authors' own label (OPC1 is the more mature OPC state, still OPC)"))

# --- GSE174332 (Pineda et al.)
PIN_SRC = ("cluster name (GEO/Gemma); Pineda et al. 2024 Cell 10.1016/j.cell.2024.02.031 (Zotero ZBCSG823) uses "
           "different names (Ex L5 VAT1L EYA4/THSD4, Ex L3-L5 SCN4B NEFH); Table S2 (subtype markers) not local")
add(study="GSE174332", cluster="Ex.L5", author_markers="L5 (name only)", source=PIN_SRC,
    reference_evidence=lambda: f"no author marker; query {qfrac('GSE174332', 'Ex.L5', ['RORB', 'FEZF2', 'POU3F1'])}",
    marker_source_doi="none", marker_source_location="no marker in name or local text",
    proposed_label="Glutamatergic",
    reasoning="layer name only; L5 holds IT, ET and NP, so no specific label; current L5 ET is not supported")
add(study="GSE174332", cluster="Ex.L5_L6", author_markers="L5-L6 (name only)", source=PIN_SRC,
    reference_evidence=lambda: f"no author marker; query {qfrac('GSE174332', 'Ex.L5_L6', ['RORB', 'HTR2C', 'FOXP2'])}",
    marker_source_doi="none", marker_source_location="no marker in name or local text",
    proposed_label="Glutamatergic",
    reasoning="layer name only; current L5/6 NP rests on the layer range, not a marker")
add(study="GSE174332", cluster="Ex.L5b_UMN_CT",
    author_markers="L5b, UMN, CT (corticothalamic) in name; no gene",
    source=PIN_SRC,
    reference_evidence=lambda: (f"no author gene; query HTR2C/FOXP2/SYT6/POU3F1 "
                                f"{qfrac('GSE174332', 'Ex.L5b_UMN_CT', ['HTR2C', 'FOXP2', 'SYT6', 'POU3F1'])}"),
    marker_source_doi="none", marker_source_location="projection class stated in name, no marker gene",
    proposed_label="deep layer non-IT",
    reasoning=("the authors name it CT (non-IT) but give no gene; L5 CT is not a benchmark subclass and the "
               "query profile (HTR2C 90%) argues against L6 CT, so coarse non-IT; current L5 ET contradicts 'CT'"))
add(study="GSE174332", cluster="Ex.L5b_UMN_PT",
    author_markers="L5b, UMN, PT (pyramidal tract) in name; Pineda text: L5 VAT1L+ UMN population expresses L5 ET markers, POU3F1 IHC",
    source=PIN_SRC + "; Pineda Results Betz section and Fig. 5A, L5 ET markers (PDF p. 12-13)",
    reference_evidence=lambda: (f"POU3F1 {rfrac(AUTH, 'POU3F1', ALLX)}; FEZF2 {rfrac(AUTH, 'FEZF2', ['L5 ET', 'L5 IT', 'L6 IT'])}; "
                                f"query {qfrac('GSE174332', 'Ex.L5b_UMN_PT', ['POU3F1', 'FEZF2', 'LRATD2'])}"),
    marker_source_doi=f"{BAKKEN}; {HODGE}; {YAO}",
    marker_source_location=("Bakken 2021 Extended Data Fig. 11e legend: 'labelled with the extratelencephalic marker POU3F1/Pou3f1'; "
                            "Hodge 2019 Extended Data Fig. 12e: POU3F1-expressing cells in 'the putative "
                            "extratelencephalic (ET) EXC L4-5 FEZF2 SCN4B cluster'; Yao 2021 Results p. 3227 (PDF p. 7): 'Fezf2, "
                            "Pou3f1, Bcl6, Bcl11b, and Etv1 for L5 PT'"),
    proposed_label="L5 ET",
    reasoning="PT is the mouse name for ET, and the ET marker POU3F1 has published support; keep L5 ET")
add(study="GSE174332", cluster="Ex.L6b", author_markers="L6b (name)", source=PIN_SRC,
    reference_evidence=lambda: f"no author gene; query {qfrac('GSE174332', 'Ex.L6b', ['TLE4', 'FOXP2', 'SYT6'])}",
    marker_source_doi="none (subclass named directly)",
    marker_source_location="cluster name equals the benchmark subclass L6b",
    proposed_label="L6b",
    reasoning="the author label names the subclass itself; keep L6b")

# --- GSE180928.1 (Lim et al. 2022)
LIM_SRC = ("cluster name (GEO/Gemma); Lim et al. 2022 Nat Commun 10.1038/s41467-022-35388-x (Zotero YPGTCST5) "
           "and its Supplementary Information (I3Y6VSFM) do not name or describe these clusters; "
           "Supplementary Data 7 (cluster markers) not local")
add(study="GSE180928.1", cluster="Glut_THEMIS", author_markers="THEMIS (name)", source=LIM_SRC,
    reference_evidence=lambda: (f"THEMIS {rfrac(AUTH, 'THEMIS', ALLX)}; query "
                                f"{qfrac('GSE180928.1', 'Glut_THEMIS', ['THEMIS', 'FEZF2', 'POU3F1'])}"),
    marker_source_doi=HODGE,
    marker_source_location=("Hodge 2019 Results 'Excitatory types often span layers': '4 THEMIS-expressing and 7 "
                            "FEZF2-expressing types in L5-L6'; Methods 'Clustering RNA-seq data': THEMIS is one of "
                            "the broad-class naming genes; Extended Data Fig. 6: 'deep (THEMIS ...; FEZF2 ...) layers'"),
    proposed_label="L2/3-6 IT",
    reasoning=("Hodge 2019 defines THEMIS as a deep-layer excitatory class separate from FEZF2 (the ET/NP/CT "
               "class); SEA-AD L6 IT and L6 IT Car3 detect it in ~90% vs <=15% in non-IT; current L5 ET is not supported. "
               "Caveats: the Hodge text we read does not state IT projection, and the query cluster detects THEMIS "
               "in only 14% of cells"))
add(study="GSE180928.1", cluster="Glut_SEMA3E", author_markers="SEMA3E (name)", source=LIM_SRC,
    reference_evidence=lambda: (f"SEMA3E {rfrac(MTG, 'SEMA3E', CENS)} (Census MTG); query "
                                f"{qfrac('GSE180928.1', 'Glut_SEMA3E', ['SEMA3E', 'FEZF2', 'POU3F1'])}"),
    marker_source_doi=HODGE,
    marker_source_location=("Hodge 2019 names SEMA3E only among genes varying within a type ('semaphorins "
                            "(SEMA3E)'); no source defines it as a subclass marker"),
    proposed_label="Glutamatergic",
    reasoning=("no published source ties SEMA3E to a subclass, so coarse label; by detection SEMA3E marks NP/CT/L6b "
               "(Census MTG 94-100% vs 15% in IT and ET), which argues against the current L5 ET"))
add(study="GSE180928.1", cluster="Glut_CTGF", author_markers="CTGF (CCN2) (name)", source=LIM_SRC,
    reference_evidence=lambda: (f"CCN2 {rfrac(MTG, 'CCN2', CENS)} (Census MTG); "
                                f"{rfrac('whole cortex (Census, ref_500)', 'CCN2', CENS)} (whole cortex); query "
                                f"{qfrac('GSE180928.1', 'Glut_CTGF', ['TLE4', 'FOXP2', 'SEMA3E'])} "
                                "(CCN2/CTGF absent from the Gemma h5ad gene set)"),
    marker_source_doi=YAO,
    marker_source_location=("Yao 2021 STAR Methods (PDF p. 26): Ctgf-T2A-dgCre crossed 'with the goal of collecting L6b "
                            "projection neurons' (mouse); no human taxonomy source found locally"),
    proposed_label="L6b",
    reasoning=("CTGF is the L6b driver line marker in mouse (Yao 2021); the human reference detection agrees if "
               "CCN2 is highest in L6b (see evidence); current Glutamatergic is coarser than the marker allows"))
add(study="GSE180928.1", cluster="N_ex5", author_markers="none (name gives no gene or layer)", source=LIM_SRC,
    reference_evidence=lambda: f"no author marker; query {qfrac('GSE180928.1', 'N_ex5', ['HTR2C', 'FOXP2', 'TLE4'])}",
    marker_source_doi="none", marker_source_location="no marker reported",
    proposed_label="Glutamatergic",
    reasoning="no author marker; keep the coarse label (the query profile looks NP-like, but that is not author evidence)")

# --- GSE152715.2 (Dugger et al. 2023, mouse P0 neocortex)
DUG_SRC = ("cluster name; Dugger et al. 2023 PLoS Genet 10.1371/journal.pgen.1010952 (Zotero NCE5FTX3; found via "
           "Europe PMC accession search), Fig. 3D legend p. 7; S2 Table (canonical markers) not local")
add(study="GSE152715.2", cluster="L2-4", author_markers="upper layers 2-4 (name, Fig. 3D legend)", source=DUG_SRC,
    reference_evidence=lambda: "not needed (upper-layer rule)",
    marker_source_doi="none (upper-layer rule)", marker_source_location="Dugger Fig. 3D legend: 'L2-4: upper layer (layers 2-4) pyramidal neurons'",
    proposed_label="L2/3-6 IT",
    reasoning="upper-layer rule: a label naming only L2 to L4 maps to L2/3-6 IT without a marker citation")
add(study="GSE152715.2", cluster="L5/6", author_markers="deep layers 5 and 6 (name, Fig. 3D legend); no subtype gene in text",
    source=DUG_SRC,
    reference_evidence=lambda: "no author marker; mouse reference not consulted",
    marker_source_doi="none", marker_source_location="Dugger Fig. 3D legend: 'L5/6 deep layer (layers 5 and 6) pyramidal neurons'",
    proposed_label="Cortical glutamatergic",
    reasoning=("deep-layer label without markers spans L5/6 IT and non-IT subclasses; use the mouse coarse "
               "family label; current NP is not supported"))

out = []
for e in E:
    e = dict(e)
    e["reference_evidence"] = e["reference_evidence"]()
    e["current_label"] = current(e["study"], e["cluster"])
    out.append(e)
cols = ["study", "cluster", "author_markers", "source", "reference_evidence", "marker_source_doi",
        "marker_source_location", "current_label", "proposed_label", "reasoning"]
pd.DataFrame(out)[cols].to_csv(os.path.join(OUT, "mapping_draft.tsv"), sep="\t", index=False)

ins = [REF_MARKERS, Q144] + list(QCHK.values()) + list(RELABEL.values()) + \
      [os.path.join(REFDIR, f) for f in REFS.values()] + qfiles
man = dict(created=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
           data_version="CELLxGENE Census 2024-07-01 (ref_500); Gemma h5ads all_homo_sapiens_samples",
           inputs={p: sha(p) for p in ins},
           outputs={os.path.basename(p): sha(p) for p in
                    [os.path.join(OUT, f) for f in ["mapping_draft.tsv", "markers_reference_extra.tsv",
                                                    "markers_GSE180928.1_extra_mean_over_samples.tsv"]]})
json.dump(man, open(os.path.join(OUT, "manifest.json"), "w"), indent=1)
print(pd.DataFrame(out)[["study", "cluster", "current_label", "proposed_label", "reference_evidence"]].to_string())
