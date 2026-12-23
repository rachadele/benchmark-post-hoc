#!/usr/bin/env python3
"""Do the eight PsychENCODE cohorts respond to benchmark settings in the same way?

For each human query study, mean per-sample subclass macro F1 under every setting
(method x reference x subsample size x cutoff). Each setting's mean across studies is
subtracted, leaving each study's deviation from the common trend; deviation profiles
are then correlated between studies. Writes stats and one figure.

Usage: psychencode_setting_profiles.py [results_dir] [out_dir]
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import glob
import hashlib
import itertools
import json
import os
import sys
from datetime import datetime, timezone

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

RES = sys.argv[1] if len(sys.argv) > 1 else (
    f"{WORKSPACE}/evaluation_summary.nf/2024-07-01/"
    "homo_sapiens_three_classifier/100/dataset_id/SCT/gap_false/params_added")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.abspath(__file__))

PE = ["CMC", "DevBrain", "MultiomeBrain", "PTSDBrainomics", "SZBDMulti-Seq", "UCLA-ASD",
      "Velmeshev-2019.1", "Velmeshev-2019.2"]
OT = ["GSE144136", "GSE157827", "GSE174332", "GSE180928.1", "GSE211870", "GSE237718",
      "Ling-2024", "Mathys-2023"]
S = PE + OT
SETTING = ["method", "reference", "subsample_ref", "cutoff"]
COLS = ["study", "query", "macro_f1", "key"] + SETTING
GROUP_NAMES = {"PE-PE": "Both PsychENCODE", "PE-OT": "PsychENCODE vs. other", "OT-OT": "Both other"}
MIN_SHARED = 50
N_PERM = 2000
rng = np.random.default_rng(0)

files = sorted(glob.glob(os.path.join(RES, "ref_*_cutoff_*_f1_results.tsv.gz")))
df = pd.concat(pd.read_csv(f, sep="\t", usecols=COLS) for f in files)
df = df[(df.key == "subclass") & df.study.isin(S)]
# macro F1 repeats on every label row of a sample; keep one per sample and setting
df = df.drop_duplicates(["query"] + SETTING)

# study x setting matrix of mean per-sample macro F1, then remove each setting's mean across studies
P = df.groupby(["study"] + SETTING).macro_f1.mean().unstack(SETTING)
D = P - P.mean(axis=0)

M = pd.DataFrame(np.nan, S, S)
for a, b in itertools.combinations(S, 2):
    shared = D.loc[[a, b]].dropna(axis=1)
    if shared.shape[1] >= MIN_SHARED:
        M.loc[a, b] = M.loc[b, a] = spearmanr(shared.loc[a], shared.loc[b])[0]


def pair_group(a, b):
    if a in PE and b in PE:
        return "PE-PE"
    if a not in PE and b not in PE:
        return "OT-OT"
    return "PE-OT"


def median_diff(pe):
    within, mixed = [], []
    for a, b in itertools.combinations(S, 2):
        v = M.loc[a, b]
        if np.isnan(v):
            continue
        if a in pe and b in pe:
            within.append(v)
        elif (a in pe) != (b in pe):
            mixed.append(v)
    return np.median(within) - np.median(mixed)


obs = median_diff(set(PE))
null = np.array([median_diff(set(rng.choice(S, len(PE), replace=False))) for _ in range(N_PERM)])
perm_p = (np.sum(null >= obs) + 1) / (N_PERM + 1)

rows = [{"study_a": a, "study_b": b, "group": pair_group(a, b), "spearman_r": M.loc[a, b],
         "n_settings": int(D.loc[[a, b]].dropna(axis=1).shape[1])}
        for a, b in itertools.combinations(S, 2) if not np.isnan(M.loc[a, b])]
rows.append({"study_a": "ALL", "study_b": "ALL", "group": "PE-PE minus PE-OT median",
             "spearman_r": obs, "perm_p": perm_p})
stats = pd.DataFrame(rows)
stats.to_csv(os.path.join(OUT, "setting_profile_spearman.tsv"), sep="\t", index=False)

fig, (ax, bx) = plt.subplots(1, 2, figsize=(22, 9), gridspec_kw={"width_ratios": [1.2, 1]})
cmap = plt.get_cmap("RdBu_r").copy()
cmap.set_bad("white")
im = ax.imshow(np.ma.masked_where(np.triu(np.ones_like(M.values, dtype=bool)) | np.isnan(M.values), M.values), vmin=-1, vmax=1, cmap=cmap)
ax.set_xticks(range(len(S)), S, rotation=90, fontsize=9)
ax.set_yticks(range(len(S)), S, fontsize=9)
ax.add_patch(plt.Rectangle((-0.5, -0.5), len(PE), len(PE), fill=False, lw=2, ec="black"))
ax.set_title("Correlation of setting deviation profiles")
fig.colorbar(im, ax=ax, shrink=0.7, label="Spearman r")

pairs = stats[stats.study_a != "ALL"]
groups = ["PE-PE", "PE-OT", "OT-OT"]
bx.boxplot([pairs[pairs.group == g].spearman_r for g in groups],
           tick_labels=[GROUP_NAMES[g] for g in groups])
for j, g in enumerate(groups):
    y = pairs[pairs.group == g].spearman_r
    bx.scatter(np.full(len(y), j + 1) + rng.uniform(-0.12, 0.12, len(y)), y, s=12, alpha=0.6)
bx.set_ylabel("Spearman r between two studies")
bx.set_title(f"permutation p = {perm_p:.3f}", fontsize=10)

png = os.path.join(OUT, "psychencode_setting_profiles.png")
fig.savefig(png, dpi=200, facecolor="white", bbox_inches="tight")

manifest = {
    "inputs": {f: hashlib.sha256(open(f, "rb").read()).hexdigest() for f in files},
    "data_version": "evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier",
    "run_at": datetime.now(timezone.utc).isoformat(),
    "settings": {"level": "subclass", "n_settings": int(P.shape[1]), "min_shared_settings": MIN_SHARED,
                 "n_perm": N_PERM, "seed": 0},
}
json.dump(manifest, open(os.path.join(OUT, "manifest_setting_profiles.json"), "w"), indent=1)
print(f"settings: {P.shape[1]}; median diff {obs:.3f}, perm p {perm_p:.4f}")
print(pairs.groupby("group").spearman_r.median().round(3).to_string())
print(png)
