#!/usr/bin/env python3
"""Method check: the subclassvasc run's brain.vascular.cell label holds Endo, PC, SMC, VLMC AND Erythroid cells
(kept cells and library sizes per donor equal the five-type sum for all 307 donors). Sum the five v2.2.0 pseudobulks
with merged_de.py's code, fit with the same limma script, and compare moderated t with the subclassvasc run's own DE.
Run: python check_vascular5.py <scratch_dir>"""
import json
import os
import sys

import merged_de as M   # reads sys.argv[1] as the scratch dir

p = ("Endo", "PC", "SMC", "VLMC", "Erythroid")
r = M.fit("check", " + ".join(p), M.PB_PIPE, [M.S[m] for m in p])
mine, run = M.read_de(r["dir"], r["name"]), M.read_de(M.VASC_PIPE, "brain.vascular.cell")
rows = {}
for c in M.CONTRASTS:
    m = mine[c].merge(run[c], on="gene", suffixes=("_mine", "_run"), how="inner")
    rows[c] = {"genes_mine": len(mine[c]), "genes_run": len(run[c]), "genes_shared": len(m),
               "spearman_t": float(m["stat_mine"].corr(m["stat_run"], method="spearman"))}
out = {"members": list(p), "donors": len(r["donors"]), "per_contrast": rows,
       "min_spearman_t": min(v["spearman_t"] for v in rows.values()),
       "pass": min(v["spearman_t"] for v in rows.values()) > 0.99}
json.dump(out, open(os.path.join(M.HERE, "method_check_vascular5.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
