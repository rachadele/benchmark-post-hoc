#!/usr/bin/env python3
"""Why taxonomy rows of the MetaNeighbor figure have no deployed F1 (Rachel, 2026-12-11).

For each taxonomy type in ovb_types.tsv: author cells and samples in the deployed counts (reference ==
whole_cortex; ../counts_scvi_rf_500.tsv.gz, ../../merge_rule_mouse/counts_mouse_scvi_rf_500.tsv.gz), cells the
classifier predicted as the type, and the coarse author labels that hold such cells instead.
F1 needs author cells of the type in at least one sample; a type with none has no F1.
Writes f1_gaps.tsv. Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I f1_gaps.py
"""
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MNA = "/space/grp/rschwartz/rschwartz/cell-type-heterogeneity/metaneighbor-analysis"
TAX = {"human": f"{MNA}/human/main/meta/ref_label_map_human.tsv", "mouse": f"{MNA}/mouse/meta/ref_label_map_mouse.tsv"}
COUNTS = {"human": f"{HERE}/../counts_scvi_rf_500.tsv.gz",
          "mouse": f"{HERE}/../../merge_rule_mouse/counts_mouse_scvi_rf_500.tsv.gz"}
# coarse author labels that can hold a type's cells, by family_cell_type (rename table)
COARSE_BY_FAMILY = {
    "human": {"immune": ["Immune"], "brain vascular cell": ["Vascular"], "glutamatergic neuron": ["Glutamatergic"],
              "GABAergic interneuron": ["GABAergic"]},
    "mouse": {"glutamatergic neuron": ["Cortical glutamatergic", "Hippocampal glutamatergic", "Neuron"],
              "GABAergic interneuron": ["GABAergic", "Neuron"], "brain vascular cell": ["Vascular"]}}


def main():
    types = pd.read_csv(f"{HERE}/ovb_types.tsv", sep="\t")
    rows = []
    for org in ("human", "mouse"):
        tax = set(pd.read_csv(TAX[org], sep="\t").label)
        c = pd.read_csv(COUNTS[org], sep="\t")
        c = c[(c.reference == "whole_cortex") & (c.n > 0)]
        auth = c.groupby("author_subclass").agg(cells=("n", "sum"), samples=("query", "nunique"),
                                                studies=("study", "nunique"))
        pred = c.groupby("predicted_subclass").n.sum()
        t = types[(types.organism == org) & types.type.isin(tax)]
        for a in sorted(set(t.type)):
            n = int(auth.cells.get(a, 0))
            if n:
                reason = "has F1"
            else:
                fam = t[t.type == a].family.iloc[0]
                held = [x for x in COARSE_BY_FAMILY[org].get(fam, []) if x in auth.index]
                reason = ("no author cells at this label" + (f"; query authors used only {' / '.join(held)} "
                          f"({int(auth.cells[held].sum())} cells)" if held else "; absent from the queries"))
            rows.append(dict(organism=org, type=a, author_cells=n, author_samples=int(auth.samples.get(a, 0)),
                             author_studies=int(auth.studies.get(a, 0)), predicted_cells=int(pred.get(a, 0)),
                             f1_possible=n > 0, reason=reason))
    d = pd.DataFrame(rows)
    d.to_csv(f"{HERE}/f1_gaps.tsv", sep="\t", index=False)
    print(d.to_string())


if __name__ == "__main__":
    main()
