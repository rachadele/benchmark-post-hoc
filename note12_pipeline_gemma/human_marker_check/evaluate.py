"""Check every human subclassmerged marker in the pipeline marker table (PR branch
origin/subclassmerged-default) against the cohort label stats from label_stats.py, and test literature
replacements for flagged labels.

For a gene and its target label: off = highest other label (named), by detection and by lognorm.
flag     : any other label has lognorm >= target, or detection >= target, or other detection > 0.5 x target.
good     : detection in target >= 0.3, target lognorm above every other label, other detection <= 0.5 x target.
Writes current_markers_<cohort>.tsv, candidates_<cohort>.tsv, data_top_<cohort>.tsv (top 5 genes per
flagged label by detection margin, among genes with detection >= 0.3).
Usage: evaluate.py COHORT [COHORT ...]
"""
import io, os, subprocess, sys
import pandas as pd

OUT = os.path.dirname(os.path.abspath(__file__))
PIPE = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev"
REF = "origin/subclassmerged-default"
tsv = subprocess.run(["git", "-C", PIPE, "show", f"{REF}:assets/cell_type_markers.tsv"],
                     capture_output=True, text=True, check=True).stdout
mk = pd.read_csv(io.StringIO(tsv), sep="\t").query("organism == 'homo_sapiens' and level == 'subclassmerged'")
cur = mk.assign(gene=mk.markers.str.split(r",\s*")).explode("gene")[["cell_type", "shortname", "gene"]]
short = mk.set_index("cell_type").shortname.to_dict()

# literature candidates per label (Hodge et al. 2019 Nature 573:61; Allen MTG/M1 taxonomy; Jakel 2019;
# Garcia et al. 2022 Nature 603:893 for vascular; Bennett 2016 for microglia)
CAND = {
    "L2/3-6 intratelencephalic projecting glutamatergic neuron": ["CUX2", "LHX2", "RORB", "SATB2", "SLC17A7", "LINC00507", "CBLN2"],
    "L5 extratelencephalic projecting glutamatergic cortical neuron": ["FEZF2", "POU3F1", "BCL11B", "VAT1L", "LRATD2", "SULF2"],
    "L6b glutamatergic cortical neuron": ["CPLX3", "CCN2", "NXPH4", "DPP4", "KCNS3"],
    "near-projecting glutamatergic cortical neuron": ["FOXP2", "TLE4", "SLC17A8", "TLL1", "TSHZ2", "HTR2C"],
    "corticothalamic-projecting glutamatergic cortical neuron": ["FOXP2", "TLE4", "SEMA3E", "SYT6", "B4GALNT3"],
    "astrocyte": ["GFAP", "AQP4", "SLC1A2", "GJA1", "ALDH1L1", "SLC1A3"],
    "brain vascular cell": ["CLDN5", "PDGFRB", "FLT1", "ABCB1", "RGS5", "EBF1"],
    "chandelier pvalb GABAergic cortical interneuron": ["PVALB", "VIPR2", "UNC5B", "NPNT"],
    "pvalb GABAergic cortical interneuron": ["PVALB", "MYO5B", "KCNS3", "MEPE"],
    "lamp5 GABAergic cortical interneuron": ["LAMP5", "NDNF", "CXCL14"],
    "sncg GABAergic cortical interneuron": ["SNCG", "RXRG", "CNR1", "CALB2"],
    "PAX6 GABAergic cortical interneuron": ["PAX6", "RELN", "SP8"],
    "sst GABAergic cortical interneuron": ["SST", "GRIK3"],
    "VIP GABAergic interneuron": ["VIP", "CALB2"],
    "oligodendrocyte": ["MOG", "MOBP", "PLP1", "ST18"],
    "oligodendrocyte precursor cell": ["PDGFRA", "VCAN", "PTPRZ1"],
    "microglial cell": ["TMEM119", "P2RY12", "CSF1R", "CX3CR1"],
    "leukocyte": ["SKAP1", "ITK", "CD163"],
}


def score(D, Lm, label, gene):
    if gene not in D.columns or label not in D.index:
        return dict(present=gene in D.columns)
    d, l = D[gene], Lm[gene]
    do, lo = d.drop(label), l.drop(label)
    r = dict(present=True, det_target=d[label], det_off=do.max(), det_off_label=short.get(do.idxmax(), do.idxmax()),
             ln_target=l[label], ln_off=lo.max(), ln_off_label=short.get(lo.idxmax(), lo.idxmax()))
    r["flag"] = (lo.max() >= l[label]) or (do.max() >= d[label]) or (do.max() > 0.5 * d[label])
    r["good"] = (d[label] >= 0.3) and (l[label] > lo.max()) and (do.max() <= 0.5 * d[label])
    return r


for coh in sys.argv[1:]:
    D = pd.read_csv(f"{OUT}/{coh}_detection.tsv.gz", sep="\t", index_col=0)
    Lm = pd.read_csv(f"{OUT}/{coh}_lognorm.tsv.gz", sep="\t", index_col=0)
    c = pd.DataFrame([dict(cell_type=r.cell_type, shortname=r.shortname, gene=r.gene, **score(D, Lm, r.cell_type, r.gene))
                      for r in cur.itertuples()])
    c.round(3).to_csv(f"{OUT}/current_markers_{coh}.tsv", sep="\t", index=False)
    k = pd.DataFrame([dict(cell_type=ct, shortname=short[ct], gene=g, current=g in set(cur[cur.cell_type == ct].gene),
                           **score(D, Lm, ct, g)) for ct, gs in CAND.items() for g in gs])
    k.round(3).to_csv(f"{OUT}/candidates_{coh}.tsv", sep="\t", index=False)
    # data-driven: per flagged label, genes with detection >= 0.3 ranked by detection margin over the best other label
    top = []
    for ct in c[c.flag == True].cell_type.unique():
        if ct not in D.index:
            continue
        marg = (D.loc[ct] - D.drop(index=ct).max()).where(D.loc[ct] >= 0.3).dropna().sort_values(ascending=False).head(5)
        for g in marg.index:
            top.append(dict(cell_type=ct, shortname=short[ct], gene=g, **score(D, Lm, ct, g)))
    pd.DataFrame(top).round(3).to_csv(f"{OUT}/data_top_{coh}.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
    cols = ["shortname", "gene", "det_target", "det_off", "det_off_label", "ln_target", "ln_off", "ln_off_label", "flag", "good"]
    print("==", coh, "current"); print(c[cols].round(2).to_string(index=False))
    print("==", coh, "candidates"); print(k[cols].round(2).to_string(index=False))
    print("==", coh, "data top"); print(pd.DataFrame(top)[cols].round(2).to_string(index=False))

# proposed set (proposed_markers_table.tsv, pipeline format) scored on every cohort given
prop = pd.read_csv(f"{OUT}/proposed_markers_table.tsv", sep="\t")
prop = prop.assign(gene=prop.markers.str.split(r",\s*")).explode("gene")
res = []
for coh in sys.argv[1:]:
    D = pd.read_csv(f"{OUT}/{coh}_detection.tsv.gz", sep="\t", index_col=0)
    Lm = pd.read_csv(f"{OUT}/{coh}_lognorm.tsv.gz", sep="\t", index_col=0)
    res += [dict(cohort=coh, cell_type=r.cell_type, shortname=r.shortname, gene=r.gene,
                 current=r.gene in set(cur[cur.cell_type == r.cell_type].gene), **score(D, Lm, r.cell_type, r.gene))
            for r in prop.itertuples()]
res = pd.DataFrame(res)
res.round(3).to_csv(f"{OUT}/proposed_markers_scored.tsv", sep="\t", index=False)
w = res.pivot_table(index=["shortname", "gene"], columns="cohort", values=["det_target", "det_off", "good"], aggfunc="first")
print("== proposed"); print(w.round(2).to_string())
