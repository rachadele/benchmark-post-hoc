"""Define analysis units so that no author cell type is dropped. Uses pseudobulk library sizes and group labels only
(no signature or F1 values). Rule, fixed before any result was computed:
  0. A type with >= 20 cases and >= 20 controls at >= 100,000 counts stays alone.
  1. Pass 1 (sparse types pool only with other sparse types; units stay disjoint). Walk the levels
     subclass (meta/relabel_homo_sapiens/CMC_relabel.tsv) -> class (meta/census_map/subclass_hierarchy_human.tsv)
     -> broad class (GABAergic, Glutamatergic, glia = Astro/Oligo/OPC/Micro, vascular/immune) -> family (neuron, non-neuron).
     At each level, for every group, pool the still-unassigned sparse types; if the summed pseudobulk meets the threshold
     the pool becomes a unit.
  2. Pass 2 (only for types still unassigned after the family level): unit = every type in the lowest group
     (subclass, class, broad class) whose summed pseudobulk meets the threshold, standalone types included. Such a unit
     overlaps standalone units.
Writes analysis_units.tsv (type -> unit, level, reason)."""
import gzip
from pathlib import Path
import pandas as pd
HERE = Path(__file__).resolve().parent
ROOT = Path("/space/grp/rschwartz/rschwartz")
PB = ROOT/"psychENCODE-reanalysis/results/author_submitted_true/class/experiment_pseudobulks/gemma/CMC/CMC_aggregated_gemma.tsv.gz"
MI = ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1_ph/per_sample_model_input.tsv"
RELABEL = ROOT/"annotation-benchmark/meta/relabel_homo_sapiens/CMC_relabel.tsv"
HIER = ROOT/"annotation-benchmark/meta/census_map/subclass_hierarchy_human.tsv"
MINLIB, MIN_PER_GROUP = 1e5, 20
GLIA = {"Astrocyte", "Oligodendrocyte", "OPC", "Microglia"}


def load_lib():
    pb = pd.read_csv(PB, sep="\t", comment="#")
    X = pb.drop(columns=["Probe", "Sequence"])
    cols = pd.DataFrame([c.split("___")[0].split("...") for c in X.columns], columns=["sample", "ct"])
    L = pd.DataFrame(dict(sample=cols["sample"], ct=cols.ct, lib=X.sum().values)).pivot(index="sample", columns="ct", values="lib").fillna(0)
    M = pd.read_csv(MI, sep="\t"); M["sample"] = M["query"].str.split(" ").str[-3:].str.join("_")
    return L, M.set_index("sample")


def hierarchy():
    r = pd.read_csv(RELABEL, sep="\t"); r["ct"] = r.cell_type.str.replace("/", ".", regex=False)
    h = pd.read_csv(HIER, sep="\t")
    # CMC's "Immune" subclass is not a subclass row in the hierarchy file (its Immune class holds Macrophage, Myeloid, B and T cells)
    h = pd.concat([h, pd.DataFrame([dict(subclass="Immune", **{"class": "Immune"}, family="Immune", **{"global": "Non-neuron"})])]).set_index("subclass")
    H = r.set_index("ct")[["subclass"]].join(h, on="subclass"); assert H["global"].notna().all()
    H["broad"] = [g if g != "Non-neuron" else ("glia" if s in GLIA else "vascular/immune") for s, g in zip(H.subclass, H["global"])]
    H["fam"] = ["non-neuron" if g == "Non-neuron" else "neuron" for g in H["global"]]
    return H


def meets(L, M, types):
    s = L[list(types)].sum(1); ok = s[s >= MINLIB].index; c = M.loc[ok, "case"].value_counts()
    return int(c.get(0, 0)), int(c.get(1, 0))


if __name__ == "__main__":
    L, M = load_lib(); H = hierarchy(); assert set(H.index) == set(L.columns), set(L.columns) ^ set(H.index)
    rows, left = [], []
    for ct in sorted(H.index):
        n0, n1 = meets(L, M, [ct])
        if min(n0, n1) >= MIN_PER_GROUP:
            rows.append(dict(cell_type=ct, unit=ct, level="alone", unit_members=ct, overlaps_standalone=False, n_control=n0, n_case=n1,
                             reason="meets threshold alone"))
        else:
            left.append(ct)
    sparse0 = list(left)
    for lev, col in (("subclass", "subclass"), ("class", "class"), ("broad class", "broad"), ("family", "fam")):
        for g, d in H.loc[left].groupby(col):
            mem = sorted(d.index); n0, n1 = meets(L, M, mem)
            if min(n0, n1) >= MIN_PER_GROUP:
                name = mem[0] if len(mem) == 1 else f"sparse {g}"
                for ct in mem:
                    rows.append(dict(cell_type=ct, unit=name, level=lev, unit_members="+".join(mem), overlaps_standalone=False, n_control=n0, n_case=n1,
                                     reason=f"pooled with sparse types of {lev} {g}"))
                left = [c for c in left if c not in mem]
    for ct in list(left):
        for lev, col in (("subclass", "subclass"), ("class", "class"), ("broad class", "broad")):
            g = H.loc[ct, col]; mem = sorted(H.index[H[col] == g]); n0, n1 = meets(L, M, mem)
            if min(n0, n1) >= MIN_PER_GROUP:
                rows.append(dict(cell_type=ct, unit=f"{lev} {g}", level=f"{lev} (with standalone types)", unit_members="+".join(mem),
                                 overlaps_standalone=True, n_control=n0, n_case=n1, reason=f"no sparse peer pool met threshold; merged into full {lev} {g}"))
                left.remove(ct); break
    assert not left, left
    U = pd.DataFrame(rows).join(H[["subclass", "class", "broad"]], on="cell_type").sort_values(["level", "unit", "cell_type"])
    U.to_csv(HERE/"analysis_units.tsv", sep="\t", index=False)
    print(U.to_string())
