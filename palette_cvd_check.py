"""Colour-vision check of manuscript_palette.tsv. For each set of colours that share a figure,
the minimum pairwise CAM02-UCS delta-E under normal vision and simulated deuteranopia,
protanopia and tritanopia (colorspacious, severity 100). Writes palette_cvd_check.json.
Run: /usr/bin/python3 palette_cvd_check.py"""
import datetime, hashlib, itertools, json, os
import numpy as np
import colorspacious as cs
from figstyle import PALETTE, PALETTE_TSV

HERE = os.path.dirname(os.path.abspath(__file__))
P = lambda lv, *ls: [(lv, l) for l in ls]
CLF = P("classifier", "scVI RF", "scVI kNN", "Seurat")
NN = ("Astrocyte", "Oligodendrocyte", "OPC", "Microglia", "Vascular")
SETS = {
    "fig1_global_and_classifier": P("global", "Glutamatergic", "GABAergic", "Non-neuronal") + CLF,
    "human_family": P("family", "Glutamatergic", "GABAergic", "Immune", *NN) + CLF,
    "mouse_family": P("family", "Cortical glutamatergic", "Hippocampal glutamatergic", "GABAergic",
                      "Cajal-Retzius cell", "Neural stem cell", "CNS macrophage", *NN) + CLF,
    "human_class": P("class", "L2/3-6 IT", "deep layer non-IT", "Chandelier", "LAMP5", "PAX6", "PVALB",
                     "SNCG", "SST", "VIP", "Immune", *NN),
    "mouse_class": P("class", "L2/3-6 IT", "deep layer non-IT", "Hippocampal neuron", "Cajal-Retzius cell",
                     "LAMP5", "PVALB", "SNCG", "SST", "VIP", "Macrophage", "Neural stem cell", *NN),
    "hippocampal_subclass_and_classifier": P("subclass", "CA1-ProS", "CA2-IG-FC", "CA3", "DG", "SUB-ProS") + CLF,
}
CONDS = {"normal": None, **{t: {"name": "sRGB1+CVD", "cvd_type": t + "anomaly", "severity": 100}
                            for t in ("deuter", "prot", "trit")}}


def ucs(hexes, cond):
    rgb = np.array([[int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)] for h in hexes])
    if cond:
        rgb = np.clip(cs.cspace_convert(rgb, cond, "sRGB1"), 0, 1)
    return cs.cspace_convert(rgb, "sRGB1", "CAM02-UCS")


out = {"palette": PALETTE_TSV, "sha256": hashlib.sha256(open(PALETTE_TSV, "rb").read()).hexdigest(),
       "generated": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
       "metric": "CAM02-UCS delta-E, CVD severity 100", "sets": {}}
for name, keys in SETS.items():
    hexes = [PALETTE[lv][l] for lv, l in keys]
    worst = (1e9, None, None, None)
    for cn, c in CONDS.items():
        U = ucs(hexes, c)
        for i, j in itertools.combinations(range(len(keys)), 2):
            d = float(np.linalg.norm(U[i] - U[j]))
            if d < worst[0]:
                worst = (d, keys[i][1], keys[j][1], cn)
    out["sets"][name] = {"n": len(keys), "min_delta_e": round(worst[0], 2), "pair": worst[1:3], "vision": worst[3]}
c, h = (PALETTE["family"][k] for k in ("Cortical glutamatergic", "Hippocampal glutamatergic"))
out["cortical_vs_hippocampal_glutamatergic"] = round(min(float(np.linalg.norm(ucs([c], v)[0] - ucs([h], v)[0])) for v in CONDS.values()), 2)
out["min_delta_e"] = min(s["min_delta_e"] for s in out["sets"].values())
json.dump(out, open(os.path.join(HERE, "palette_cvd_check.json"), "w"), indent=2)
print(json.dumps(out, indent=1))
