#!/usr/bin/env python
"""Note 5 / Figure S4 / Results numbers from one results tree, old (unlabeled-cells) vs new (rerun_ling_na_2026-12-07).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I note5_numbers.py
Each quantity uses the rule of the producer table it reads (see source column), the same rules as
benchmark-tracking/docs/preflight_2026-12-07/B_unlabeled_compute.tsv. Writes note5_old_vs_new.tsv next to this script.
"""
import os
import pandas as pd

OLD = "/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells"
NEW = os.path.dirname(os.path.abspath(__file__))
HS = "homo_sapiens"


def rd(root, rel):
    return pd.read_csv(f"{root}/{rel}", sep="\t")


def numbers(root):
    out = []
    add = lambda item, text_loc, value, src: out.append(dict(item=item, text=text_loc, value=value, source=f"{root}/{src}"))
    # classifier AUC: per study (cells pooled within study), mean over studies per organism and classifier
    src = "cutoff_eval/results/manuscript_figure/auc_vs_delta_f1.tsv"
    a = rd(root, src).query("cutoff == 0").groupby(["organism", "method"]).auc_unlabeled_lower.mean()
    add("classifier AUC, min of mean over studies", "supplement.md:88; manuscript.md:142", round(a.min(), 3), src)
    add("classifier AUC, max of mean over studies", "supplement.md:88; manuscript.md:142", round(a.max(), 3), src)
    for m, v in a[HS].items():
        add(f"classifier AUC human {m} (Fig S4A label)", "Figure S4A", round(v, 3), src)
    add("human studies in classifier AUC", "supplement.md:84,245", int(rd(root, src).query("organism == @HS").study.nunique()), src)
    # Youden-optimal threshold
    src = "cutoff_eval/results/manuscript_figure/optimal_threshold.tsv"
    o = rd(root, src)
    add("optimal threshold min", "supplement.md:88; manuscript.md:146", round(o.optimal_threshold.min(), 2), src)
    add("optimal threshold max", "supplement.md:88; manuscript.md:146", round(o.optimal_threshold.max(), 2), src)
    add("median % unlabeled unknown at optimum (all rows)", "supplement.md:88; manuscript.md:146", round(100 * o.tpr_unlabeled_unknown.median(), 1), src)
    add("median % labeled unknown at optimum (all rows)", "supplement.md:88; manuscript.md:146", round(100 * o.fpr_labeled_unknown.median(), 1), src)
    h = o[o.organism == HS]
    add("human median % unlabeled unknown at optimum", "(context)", round(100 * h.tpr_unlabeled_unknown.median(), 1), src)
    add("human median % labeled unknown at optimum", "(context)", round(100 * h.fpr_labeled_unknown.median(), 1), src)
    for m, g in h.groupby("method"):
        add(f"human {m} optimal threshold median (Fig S4C dot)", "Figure S4C", round(g.optimal_threshold.median(), 3), src)
        add(f"human {m} optimal threshold range", "Figure S4C", f"{g.optimal_threshold.min():.3f}-{g.optimal_threshold.max():.3f}", src)
    # MAD AUC: mean over Figure S4 studies. auc_unlabeled_higher pools cells within a study (the Note 5 method, kept for
    # comparability); auc_sample_mean (mad_sweep.py, 2026-12-09) is per sample, mean over samples, then mean over studies.
    # combined = cutoff-normalized max (max_i d_i / c_i, c = 5, 5, 20, 5) from 2026-12-09; raw max before.
    for org, lab in (("homo_sapiens", "human"), ("mus_musculus", "mouse")):
        src = f"qc_mask_overlap/results/{org}/mad_sweep_full/mad_auc.tsv"
        m = rd(root, src)
        m = m[m.in_fig_s4 & ~m.study.str.startswith("pooled")]
        # Ling-2024 rule (rerun copy, 2026-12-08): studies with no mito AUC (no chrM genes) are left out of mito and combined
        nomito = set(m.study) - set(m.loc[(m.metric == "mito") & m.auc_unlabeled_higher.notna(), "study"])
        m = m[~(m.study.isin(nomito) & m.metric.isin(["mito", "combined"]))]
        for k, v in m.groupby("metric").auc_unlabeled_higher.mean().items():
            add(f"MAD AUC {lab} {k} (mean over studies)", "supplement.md:91", round(v, 3), src)
        if "auc_sample_mean" in m:
            for k, v in m.groupby("metric").auc_sample_mean.mean().items():
                add(f"MAD AUC {lab} {k} (per sample, mean over samples then studies)", "supplement.md:91", round(v, 3), src)
        add(f"{lab} studies in MAD AUC", "supplement.md:91", int(m.study.nunique()), src)
        for k, g in m.groupby("metric"):
            add(f"{lab} studies in MAD AUC {k}", "supplement.md:91", int(g.study.nunique()), src)
        add(f"{lab} studies excluded from mito and combined MAD", "supplement.md:91", ",".join(sorted(nomito)) or "none", src)
    # combined MAD at its optimum, human
    src = "qc_mask_overlap/results/mad_optimal_k/optimal_threshold_summary.tsv"
    s = rd(root, src).query("organism == @HS and filter == 'mad_combined' and rule == 'exact'").iloc[0]
    add("human combined MAD optimum: median % unlabeled flagged", "supplement.md:91", round(s.median_pct_unlabeled_flagged, 1), src)
    add("human combined MAD optimum: median % labeled flagged", "supplement.md:91", round(s.median_pct_labeled_flagged, 1), src)
    # from 2026-12-09 the combined threshold is on the MAD-cutoff scale k (flag when max_i d_i / c_i > k / 5; mad_optimal_k.py)
    add("human combined MAD optimal k median", "supplement.md:91 (one to two MADs)", round(s.median_threshold, 2), src)
    add("human studies in combined MAD optimum", "supplement.md:91", int(s.n_studies), src)
    # default mask and residual filter, human
    src = "qc_mask_overlap/results/homo_sapiens/mad_sweep_full/mad_sweep_summary.tsv"
    s = rd(root, src).set_index("metric")
    add("human default mask: median % unlabeled flagged", "supplement.md:104", round(100 * s.loc["pipeline_mask", "median_tpr_default"], 1), src)
    add("human default mask: median % labeled flagged", "supplement.md:104", round(100 * s.loc["pipeline_mask", "median_fpr_default"], 2), src)
    add("human residual filter: median % unlabeled flagged", "supplement.md:222", round(100 * s.loc["resid", "median_tpr_default"], 1), src)
    # Scrublet, human
    src = "qc_mask_overlap/results/homo_sapiens/doublets/doublet_fractions_summary.tsv"
    if os.path.exists(f"{root}/{src}"):
        d = rd(root, src).set_index("group")
        add("human Scrublet: median % unlabeled doublets", "supplement.md:95", round(100 * d.loc["unlabeled", "median_frac_doublet"], 1), src)
        add("human Scrublet: median % labeled doublets", "supplement.md:95", round(100 * d.loc["labeled", "median_frac_doublet"], 1), src)
    # confidence vs MAD distance, human (median over samples, then median over studies)
    src = "confidence_qc/results/rho_summary.tsv"
    r = rd(root, src).query("organism == @HS and scope == 'all'").set_index(["method", "variant", "metric"]).median_over_studies
    for meth, mets in {"scvi_rf": ["d_umi", "d_genes", "d_mito"], "scvi_knn": ["d_mito"], "seurat": ["d_mito"]}.items():
        for v in ["labeled", "labeled_unlabeled_run", "with_unlabeled"]:
            for k in mets:
                add(f"human rho {meth} {v} {k}", "supplement.md:93; Figure S4E", round(r.loc[(meth, v, k)], 3), src)
    return pd.DataFrame(out)


o, n = numbers(OLD), numbers(NEW)
t = o.merge(n, on=["item", "text"], how="outer", suffixes=("_old", "_new"))
t["changed"] = t.value_old.astype(str) != t.value_new.astype(str)
t.to_csv(f"{NEW}/note5_old_vs_new.tsv", sep="\t", index=False)
print(t[["item", "text", "value_old", "value_new", "changed"]].to_string())
