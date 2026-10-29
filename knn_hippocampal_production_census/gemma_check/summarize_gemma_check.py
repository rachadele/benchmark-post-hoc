import json,sys,csv
O=sys.argv[1]
rows=[]
for gse,eid,part in [("GSE152715.1",41949,"Ammon's horn"),("GSE152715.2",41967,"neocortex")]:
    d=json.load(open(f"{O}/{eid}.singleCellDimension.json"))["data"]
    for cta in sorted(d["cellTypeAssignments"],key=lambda c:c["id"]):
        lab={str(c["id"]):c["value"] for c in cta["cellTypes"]}
        for k,n in sorted(cta["numberOfAssignedCellsByCellType"].items(),key=lambda x:-x[1]):
            rows.append([gse,eid,part,cta["id"],cta["name"].rsplit("-",1)[1],cta["preferred"],lab[k],n,d["numberOfCells"]])
w=csv.writer(open(f"{O}/gemma_cta_counts.tsv","w"),delimiter="\t")
w.writerow(["dataset","ee_id","organism_part","cta_id","level","preferred","cell_type","n_cells","n_cells_total"]); w.writerows(rows)
loc={r["dataset"]:r for r in csv.DictReader(open(sys.argv[2]),delimiter="\t")}
hip={"CA1-prosubiculum hippocampal neuron","CA2-IG-FC hippocampal neuron","CA3 hippocampal neuron","dentate gyrus neuron","subiculum-prosubiculum hippocampal neuron"}
out=csv.writer(open(f"{O}/summary.tsv","w"),delimiter="\t")
out.writerow(["dataset","ee_id","organism_part","cta_ids_class_family_subclass","preferred_cta","author_cta","gemma_n_cells","gemma_n_glutamatergic_family","gemma_n_hippocampal_class","gemma_n_hippocampal_subclass","gemma_n_exc_nonhippocampal","gemma_frac_exc_hippocampal","local_n_cells","local_n_pred_excitatory","local_n_exc_hippocampal","local_frac_exc_hippocampal","local_frac_exc_hippocampal_unmasked","counts_match_local"])
for gse in ["GSE152715.1","GSE152715.2"]:
    R=[r for r in rows if r[0]==gse]
    g=lambda lvl,ct:sum(r[7] for r in R if r[4]==lvl and r[6] in ct)
    exc=g("family",{"glutamatergic neuron"}); hc=g("class",{"hippocampal neuron"}); hs=g("subclass",hip)
    ids=",".join(str(next(r[3] for r in R if r[4]==l)) for l in ["class","family","subclass"])
    pref=next(f"{r[3]} ({r[4]})" for r in R if r[5])
    L=loc[gse]; f=round(hc/exc,3)
    out.writerow([gse,R[0][1],R[0][2],ids,pref,"none",R[0][8],exc,hc,hs,exc-hc,f,L["n_cells"],L["n_pred_excitatory"],L["n_exc_hippocampal"],L["frac_exc_hippocampal"],L["frac_exc_hippocampal_unmasked"],str(int(L["n_cells"])==R[0][8] and int(L["n_pred_excitatory"])==exc and int(L["n_exc_hippocampal"])==hc==hs)])
