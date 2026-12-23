#!/usr/bin/env python3
"""
Fairer reference comparison: does the reference ranking survive when references are not excused for cell types they lack?

Benchmark macro F1 averages per-label F1 only over labels the reference has (annotation-benchmark/score/bin/utils.py,
evaluate_sample_predictions sets F1 to NaN where ref_support == 0). Per sample we recompute macro F1 from per-label F1
under three schemes:
  baseline   labels with query support > 0 and present in the reference (reproduces the stored macro_f1)
  shared     labels with query support > 0 and present in EVERY reference of the organism
  penalized  labels with query support > 0 and present in at least one reference; F1 = 0 where this reference lacks it
"Present in the reference" means ref_support > 0 as the benchmark computes it (counts flattened across keys, so a coarse
author label such as "GABAergic" at subclass level counts as present); ref_counts.tsv labels seen in the data must be a subset.
Labels absent from every reference are left out of all schemes; their cells are counted in coverage.tsv.
Each scheme's per-sample table is ranked with evaluation_summary.nf/bin/plot_config_ranking.py (study = unit, studies with
a result in every config, paired bootstrap over studies). Pairwise: each reference vs whole cortex on their shared labels.

Outputs (--out_dir): ranking.tsv, pairwise_vs_whole_cortex.tsv, coverage.tsv, fig_reference_coverage.png, manifest.json
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import argparse, hashlib, json, subprocess, sys, tempfile
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(WORKSPACE)
SUMMARY = ROOT / "evaluation_summary.nf/2024-07-01"
ORGS = {
    "homo_sapiens": SUMMARY / "homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20/100/dataset_id/SCT/gap_false",
    "mus_musculus": SUMMARY / "mus_musculus_census_map_fixes/100/dataset_id/SCT/gap_false",
}
REFS = str(ROOT) + "/annotation-benchmark/data/refs_scvi/{org}/2024-07-01/brain/dataset_id/sub_{sub}/refs"
RANKER = ROOT / "evaluation_summary.nf/bin/plot_config_ranking.py"
SCHEMES = ["baseline", "shared", "penalized"]
PLOT_SCHEMES = ["baseline", "penalized"]  # Figure S5 shows the default and the coverage penalty; shared stays in ranking.tsv
METHODS = {"scvi_rf": "scVI + RF", "scvi_knn": "scVI + kNN", "seurat": "Seurat"}
COLORS = {"baseline": "#7F7F7F", "shared": "#0072B2", "penalized": "#E69F00"}
SCHEME_NAMES = {"baseline": "Own types", "shared": "Shared types", "penalized": "Missing types F1 = 0"}
ORG_NAMES = {"homo_sapiens": "Human", "mus_musculus": "Mouse"}
# display names as in sc-manuscript Figure 2 (evaluation_summary.nf/bin/plot_combined_figures.R)
REF_NAMES = {"DAGA": "AnG", "DACCA": "ACC", "DDPCD": "DFC", "DPAC": "A1", "DPSCS": "S1", "DPVC": "V1",
             "HMCAS": "MCA (SMART-seq)", "WT-DSADAS": "SEA-AD DLPFC", "WT-MSADAS": "SEA-AD MTG",
             "STDFTD": "dlPFC (snRNA)", "AITAEAOMPMCCT": "Motor Cortex Atlas", "SRFACHR1": "Ctx & Hippo (10x)",
             "SRFACHRSV": "Ctx & Hippo (SS v4)", "WC": "Aggregated"}


def plot_figure(rank, out_dir, sub):
    """Figure S2 at print size (183 mm, figstyle.py): rows organism (reference blocks), columns method,
    one point and bootstrap 95% interval per scheme. Layout QA blocks export on failure."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    import figstyle as fs
    from matplotlib.lines import Line2D
    r = rank[(rank.key == "subclass") & (rank.subsample_ref == sub) & rank.scheme.isin(PLOT_SCHEMES)]
    orders = {org: r[(r.organism == org) & (r.scheme == "penalized")].groupby("reference").mean_macro_f1.mean()
              .sort_values().index for org in ORGS}
    row_h, left, right, top, bottom, gap, vgap = 0.27, 1.6, 0.36, 0.42, 0.62, 0.12, 0.22
    W = fs.FULL_W
    hs = {org: len(o) * row_h + 0.1 for org, o in orders.items()}
    H = top + sum(hs.values()) + vgap + bottom
    pw = (W - left - right - 2 * gap) / 3
    fig = plt.figure(figsize=(W, H))
    lo = np.floor((r.ci_lo.min() - 0.01) * 20) / 20
    y0 = H - top
    axes = []
    for i, org in enumerate(ORGS):
        order = orders[org]
        y0 -= hs[org]
        for j, meth in enumerate(METHODS):
            ax = fig.add_axes([(left + j * (pw + gap)) / W, y0 / H, pw / W, hs[org] / H])
            ro = r[(r.organism == org) & (r.method == meth)]
            for k, scheme in enumerate(PLOT_SCHEMES):
                g = ro[ro.scheme == scheme].set_index("reference").loc[order]
                y = np.arange(len(order)) + (0.5 - k) * 0.3
                ax.errorbar(g.mean_macro_f1, y, xerr=[g.mean_macro_f1 - g.ci_lo, g.ci_hi - g.mean_macro_f1],
                            fmt="o", color=COLORS[scheme], ms=3.5, lw=1.0, capsize=0)
            ax.set_ylim(-0.55, len(order) - 0.45)
            ax.set_yticks(range(len(order)))
            ax.set_yticklabels([REF_NAMES.get(x, x) for x in order] if j == 0 else [])
            hi = np.ceil((r.ci_hi.max() + 0.01) * 50) / 50
            ax.set_xlim(lo, hi)
            ax.set_xticks(np.arange(np.ceil(lo * 10) / 10, hi - 0.03, 0.1))  # no tick at the shared edge
            ax.grid(axis="x", lw=0.5, alpha=0.3)
            if i == 0:
                ax.set_title(METHODS[meth].replace(" + ", " "), fontsize=fs.TXT, pad=3)
                ax.tick_params(labelbottom=False)
            if j == 2:
                ax.text(1.03, 0.5, ORG_NAMES[org], transform=ax.transAxes, rotation=270, va="center",
                        ha="left", fontsize=fs.TXT, fontweight="bold")
            if i == 1 and j == 1:
                ax.set_xlabel("Mean subclass macro F1 across studies")
            axes.append(ax)
        y0 -= vgap
    fig.legend(handles=[Line2D([], [], color=COLORS[s], marker="o", ms=4, lw=1.0, label=SCHEME_NAMES[s]) for s in PLOT_SCHEMES],
               loc="upper center", bbox_to_anchor=(0.5, 1 - 0.02 / H), ncol=2, borderaxespad=0, columnspacing=1.5)
    fs.save(fig, out_dir / "fig_reference_coverage.png", qa_json=out_dir / "fig_reference_coverage_layout_qa.json",
            title_axes=axes)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def ref_sets(org, sub, key):
    out = {}
    for f in sorted(Path(REFS.format(org=org, sub=sub)).glob("*.ref_counts.tsv")):
        d = pd.read_csv(f, sep="\t")
        out[f.name.removesuffix(".ref_counts.tsv")] = set(d[(d.key == key) & (d.ref_support > 0)].label)
    return out


def bootstrap_diff(S, n_boot=2000, seed=42):
    rng = np.random.default_rng(seed)
    X = S.to_numpy()
    b = np.array([X[i].mean() for i in rng.integers(0, len(X), size=(n_boot, len(X)))])
    return np.percentile(b, [2.5, 97.5])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out_dir", type=Path, default=Path(__file__).resolve().parent)
    p.add_argument("--subsamples", default="100,500")
    p.add_argument("--keys", default="subclass,class")
    p.add_argument("--plot_only", action="store_true", help="redraw the figure from <out_dir>/ranking.tsv")
    p.add_argument("--mouse_ranking", type=Path, default=Path(__file__).resolve().parent / "mouse_split_taxonomy/ranking.tsv",
                   help="with --plot_only: mouse rows come from this table (split-taxonomy rerun, run_cov_split.py)")
    a = p.parse_args()
    if a.plot_only:
        rank = pd.read_csv(a.out_dir / "ranking.tsv", sep="\t")
        mm = pd.read_csv(a.mouse_ranking, sep="\t")
        assert set(mm.organism) == {"mus_musculus"}
        rank = pd.concat([rank[rank.organism != "mus_musculus"], mm], ignore_index=True)
        plot_figure(rank, a.out_dir, int(a.subsamples.split(",")[0]))
        return
    rank_rows, pair_rows, cov_rows, inputs = [], [], [], {}
    tmp = Path(tempfile.mkdtemp())
    for org, base in ORGS.items():
        sr = base / "aggregated_results/files/sample_results.tsv.gz"
        inputs[str(sr)] = sha256(sr)
        acr = pd.read_csv(sr, sep="\t", usecols=["study", "reference", "reference_acronym"]).drop_duplicates()
        studies = set(acr.study)  # final studies used by the config ranking
        acronym = dict(zip(acr.reference.str.replace(" ", "_"), acr.reference_acronym))
        for sub in a.subsamples.split(","):
            f = base / f"params_added/ref_{sub}_cutoff_0_f1_results.tsv.gz"
            inputs[str(f)] = sha256(f)
            for rc in Path(REFS.format(org=org, sub=sub)).glob("*.ref_counts.tsv"):
                inputs[str(rc)] = sha256(rc)
            d0 = pd.read_csv(f, sep="\t", usecols=["study", "query", "reference", "label", "f1_score", "support",
                                                   "ref_support", "method", "key", "macro_f1", "cutoff"])
            d0 = d0[d0.study.isin(studies) & (d0.cutoff == 0)]
            for key in a.keys.split(","):
                dk = d0[d0.key == key]
                rs = {r: set(g.label[g.ref_support > 0]) for r, g in dk.groupby("reference")}
                assert all(v & set(dk.label[dk.reference == r]) <= rs[r] for r, v in ref_sets(org, sub, key).items()), "ref_counts not within ref_support"
                union, inter = set.union(*rs.values()), set.intersection(*rs.values())
                d = dk[dk.support > 0].copy()
                d["in_ref"] = d.ref_support > 0
                d["in_union"], d["in_shared"] = d.label.isin(union), d.label.isin(inter)
                tag = dict(organism=org, subsample_ref=int(sub), key=key)

                # per-sample macro F1 under each scheme
                per = {
                    "baseline": d[d.in_ref].groupby(["study", "query", "reference", "method"]).f1_score.mean(),
                    "shared": d[d.in_shared].groupby(["study", "query", "reference", "method"]).f1_score.mean(),
                    "penalized": d[d.in_union].assign(f=lambda x: x.f1_score.where(x.in_ref, 0.0))
                                  .groupby(["study", "query", "reference", "method"]).f.mean(),
                }
                stored = d.groupby(["study", "query", "reference", "method"]).macro_f1.first()
                assert np.allclose(per["baseline"], stored.loc[per["baseline"].index], equal_nan=True)
                for scheme, s in per.items():
                    t = s.rename("macro_f1").reset_index().assign(cutoff=0.0, key=key, subsample_ref=sub)
                    t["reference_acronym"] = t.reference.map(acronym)
                    fn = tmp / f"{org}_{sub}_{key}_{scheme}.tsv.gz"
                    t.to_csv(fn, sep="\t", index=False)
                    od = tmp / fn.name.removesuffix(".tsv.gz")
                    subprocess.run([sys.executable, str(RANKER), "--sample_results", str(fn), "--out_dir", str(od),
                                    "--key", key, "--subsample_ref", sub, "--cutoffs", "0"], check=True,
                                   stdout=subprocess.DEVNULL)
                    r = pd.read_csv(od / "config_ranking.tsv", sep="\t")
                    n_st = t.groupby("study").ngroups
                    r["rank_within_method"] = r.groupby("method").mean_macro_f1.rank(ascending=False).astype(int)
                    rank_rows.append(r.assign(scheme=scheme, n_labels=len(inter) if scheme == "shared" else np.nan,
                                              n_studies=n_st, **tag))

                # pairwise: each reference vs whole cortex on their shared labels
                for ref in rs:
                    if ref == "whole_cortex":
                        continue
                    lab = rs[ref] & rs["whole_cortex"]
                    x = d[d.label.isin(lab) & d.reference.isin([ref, "whole_cortex"])]
                    m = x.groupby(["study", "query", "reference", "method"]).f1_score.mean()
                    st = m.groupby(["study", "reference", "method"]).mean().unstack("reference").dropna()
                    for meth, g in st.groupby(level="method"):
                        diff = g[ref] - g["whole_cortex"]
                        lo, hi = bootstrap_diff(diff)
                        pair_rows.append(dict(**tag, method=meth, reference=acronym.get(ref, ref), n_shared_labels=len(lab),
                                              n_studies=len(g), ref_f1=g[ref].mean(), whole_cortex_f1=g["whole_cortex"].mean(),
                                              diff=diff.mean(), diff_lo=lo, diff_hi=hi, studies_ref_better=int((diff > 0).sum())))

                # coverage: evaluated query cells in types each reference lacks (sub 100 only; query side does not change)
                if sub == a.subsamples.split(",")[0]:
                    q = d.drop_duplicates(["study", "query", "label"])[["study", "query", "label", "support"]]
                    for ref, labs in rs.items():
                        for study, g in q.groupby("study"):
                            miss = g[g.label.isin(union) & ~g.label.isin(labs)]
                            cov_rows.append(dict(organism=org, key=key, study=study, reference=acronym.get(ref, ref),
                                                 n_cells=int(g.support.sum()), n_cells_missing_type=int(miss.support.sum()),
                                                 frac_missing=miss.support.sum() / g.support.sum(),
                                                 n_cells_in_no_reference=int(g[~g.label.isin(union)].support.sum()),
                                                 missing_types=";".join(sorted(miss.label.unique()))))

    rank = pd.concat(rank_rows)
    cols = ["organism", "subsample_ref", "key", "scheme", "method", "reference", "mean_macro_f1", "ci_lo", "ci_hi",
            "rank_within_method", "rank", "indistinguishable_from_best", "n_studies", "n_labels"]
    rank[cols].sort_values(cols[:4] + ["rank_within_method"]).to_csv(a.out_dir / "ranking.tsv", sep="\t", index=False)
    pd.DataFrame(pair_rows).to_csv(a.out_dir / "pairwise_vs_whole_cortex.tsv", sep="\t", index=False)
    cov = pd.DataFrame(cov_rows)
    tot = cov.groupby(["organism", "key", "reference"])[["n_cells", "n_cells_missing_type"]].sum().reset_index().assign(study="ALL")
    tot["frac_missing"] = tot.n_cells_missing_type / tot.n_cells
    pd.concat([cov, tot]).to_csv(a.out_dir / "coverage.tsv", sep="\t", index=False)

    plot_figure(rank, a.out_dir, int(a.subsamples.split(",")[0]))

    json.dump({
        "script": str(Path(__file__).resolve()), "script_sha256": sha256(Path(__file__).resolve()),
        "ranker": str(RANKER), "ranker_sha256": sha256(RANKER),
        "command": " ".join(sys.argv), "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
        "data_version": "census 2024-07-01; homo_sapiens_three_classifier_cmc_only and mus_musculus_census_map_fixes; "
                        "subsample_query 100; cutoff 0",
        "inputs": {k: {"sha256": v, "mtime": datetime.fromtimestamp(Path(k).stat().st_mtime).isoformat(timespec="seconds")}
                   for k, v in sorted(inputs.items())},
    }, open(a.out_dir / "manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
