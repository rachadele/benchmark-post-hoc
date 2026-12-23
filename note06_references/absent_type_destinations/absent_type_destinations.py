#!/usr/bin/env python3
"""
Where do query cells of an author subclass that a reference lacks get assigned, and how much of the
receiving label do they make up? (sc-manuscript Supplementary Note 6, part 3, and its figure.)

extract  For every (method, study, reference, query) whose subclass F1 table (ref_<--ref_size, default 100>, cutoff 0) holds an author
         label with query support > 0 and ref_support == 0 ("absent", as in reference_coverage.py), read the per-cell
         predictions and count the predicted subclass of the absent-type cells. Writes destinations.tsv
         (organism, method, reference, absent_type, predicted_label, n_cells, n_type, pct). The per-cell author labels
         must reproduce the F1 table's support, and the top label must match reference_coverage's
         absent_type_assignments.tsv.
plot     Draws fig_absent_type_destinations.png from destinations.tsv and the contamination tables of
         reference_coverage (share of all calls of a label, over every query, whose author type the reference lacks).

Human: homo_sapiens_three_classifier_cmc_only, predictions of knn-and-ma-et-al. Mouse: mus_musculus_split_taxonomy,
predictions of annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs. Writes manifest.json.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import NF_RESULTS, REPO_ROOT, WORKSPACE  # noqa: E402  (config/paths.env)
import argparse, hashlib, json, sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = Path(WORKSPACE)
SUMMARY = ROOT / "evaluation_summary.nf/2024-07-01"
RC = Path(REPO_ROOT) / "note06_references/reference_coverage"
RES = Path(NF_RESULTS)


def orgs(ref="100"):
    """Inputs at <ref> reference cells per type. reference_coverage tables for ref != 100 live in its ref<ref>/ subfolders
    (absent_type_assignments.py --ref_size <ref>)."""
    sub = "" if str(ref) == "100" else f"ref{ref}"
    return {
        "homo_sapiens": dict(
            summary=SUMMARY / "homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20/100/dataset_id/SCT/gap_false",
            pred=RES / f"relabel-author-markers-2026-11-20/merged_input/100/dataset_id/SCT/gap_false/ref_{ref}/cutoff_0",
            assign=RC / sub / "absent_type_assignments.tsv", contam=RC / sub / "contamination_by_predicted_label.tsv"),
        "mus_musculus": dict(
            summary=SUMMARY / "mus_musculus_split_taxonomy/100/dataset_id/SCT/gap_false",
            pred=RES / f"annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs/ref_{ref}/cutoff_0",
            assign=RC / "mouse_split_taxonomy" / sub / "absent_type_assignments.tsv",
            contam=RC / "mouse_split_taxonomy" / sub / "contamination_by_predicted_label.tsv"),
    }


ORGS = orgs()


def data_version(ref="100"):
    return (f"census 2024-07-01; ref_{ref}, cutoff 0, subclass; human homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20 "
            "(predictions relabel-author-markers-2026-11-20/merged_input); mouse mus_musculus_split_taxonomy (predictions "
            "annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs)")
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
# display names as in Figure S5 (reference_coverage.py)
REF_NAMES = {"DAGA": "AnG", "DACCA": "ACC", "DDPCD": "DFC", "DPAC": "A1", "DPSCS": "S1", "DPVC": "V1",
             "HMCAS": "MCA (SMART-seq)", "WT-DSADAS": "SEA-AD DLPFC", "WT-MSADAS": "SEA-AD MTG",
             "STDFTD": "dlPFC (snRNA)", "AITAEAOMPMCCT": "Motor Cortex Atlas", "SRFACHR1": "Ctx & Hippo (10x)",
             "SRFACHRSV": "Ctx & Hippo (SS v4)", "WC": "Aggregated"}
TYPE_NAMES = {"T Cell": "T cell", "SMC": "Smooth\nmuscle", "OPC": "OPC", "Hippocampal glutamatergic": "Hippo. glut.",
              "Neural stem cell": "Neural stem\ncell"}
LABEL_NAMES = {"Cortical glutamatergic": "Cortical glut.", "Cajal-Retzius cell": "Cajal-Retzius",
               "Oligodendrocyte": "Oligodendrocyte", "deep layer non-IT": "Deep non-IT"}
TYPE_ORDER = {"homo_sapiens": ["Pericyte", "SMC", "Immune", "T Cell", "Chandelier", "SNCG", "PAX6"],
              "mus_musculus": ["OPC", "Macrophage", "Neural stem cell", "Pericyte", "CA1-ProS", "CA3", "DG",
                               "Hippocampal glutamatergic"]}
MIN_PCT = 20  # predicted labels shown as columns: >= MIN_PCT of some row (mean over classifiers); the rest is "Other"


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_pred(args):
    path, tag, labels = args
    x = pd.read_csv(path, sep="\t", usecols=["subclass", "predicted_subclass", "confidence"])
    return x[x.subclass.isin(labels)].assign(**tag)


def extract(threads, ref_size="100", cutoffs=(0.0,), out_dir=HERE):
    out, inputs = [], {}
    for org, c in ORGS.items():
        sr = c["summary"] / "aggregated_results/files/sample_results.tsv.gz"
        f1 = c["summary"] / f"params_added/ref_{ref_size}_cutoff_0_f1_results.tsv.gz"
        acr = pd.read_csv(sr, sep="\t", usecols=["study", "reference", "reference_acronym"]).drop_duplicates()
        acronym = dict(zip(acr.reference.str.replace(" ", "_"), acr.reference_acronym))
        d = pd.read_csv(f1, sep="\t", usecols=["study", "query", "reference", "label", "support", "ref_support",
                                                "method", "key", "cutoff"])
        d = d[(d.key == "subclass") & (d.cutoff == 0) & d.study.isin(set(acr.study)) & (d.support > 0)]
        d["reference"] = d.reference.str.replace(" ", "_")
        absent = d[d.ref_support == 0]
        jobs = []
        for (meth, study, ref, q), g in absent.groupby(["method", "study", "reference", "query"]):
            hits = list((c["pred"] / meth / study / ref / q / "predicted_meta").glob(f"{q}_{ref}.predictions.0.0.tsv.gz"))
            assert len(hits) == 1, (meth, study, ref, q)
            jobs.append((hits[0], dict(method=meth, study=study, reference=ref, query=q), set(g.label)))
        with ThreadPoolExecutor(threads) as ex:
            cells = pd.concat(ex.map(read_pred, jobs), ignore_index=True)
        n = cells.groupby(["method", "study", "reference", "query", "subclass"]).size()
        s = absent.set_index(["method", "study", "reference", "query", "label"]).support
        assert (n.reindex(s.index).fillna(0).astype(int) == s.astype(int)).all(), "author labels do not match F1 support"
        print(org, len(jobs), "prediction files", len(cells), "absent-type cells", file=sys.stderr)
        h = hashlib.sha256()
        for path, _, _ in sorted(jobs, key=lambda j: str(j[0])):
            h.update(sha256(path).encode())
        inputs[str(sr)], inputs[str(f1)] = sha256(sr), sha256(f1)
        inputs[f"{c['pred']} ({len(jobs)} predictions.0.0.tsv.gz files; sha256 of their concatenated sha256s)"] = h.hexdigest()
        # a cutoff c turns a call into "unknown" when confidence <= c (annotation-benchmark/score/bin/utils.py)
        ts = []
        for cut in cutoffs:
            x = cells.assign(reference=cells.reference.map(acronym))
            if cut > 0:
                x["predicted_subclass"] = x.predicted_subclass.where(x.confidence > cut, "unknown")
            tc = (x.groupby(["method", "reference", "subclass", "predicted_subclass"]).size().rename("n_cells").reset_index()
                  .rename(columns={"subclass": "absent_type", "predicted_subclass": "predicted_label"}))
            tc["n_type"] = tc.groupby(["method", "reference", "absent_type"]).n_cells.transform("sum")
            tc["pct"] = 100 * tc.n_cells / tc.n_type
            ts.append(tc.assign(cutoff=cut))
        t_all = pd.concat(ts, ignore_index=True)
        t = t_all[t_all.cutoff == 0].drop(columns="cutoff")
        # cross-check with reference_coverage/absent_type_assignments.tsv (top label and cell count)
        a = pd.read_csv(c["assign"], sep="\t")
        a = a[a.organism == org]
        top = t.sort_values("pct", ascending=False).groupby(["method", "reference", "absent_type"]).head(1)
        m = top.merge(a, on=["method", "reference", "absent_type"], how="outer", indicator=True)
        assert (m._merge == "both").all(), m[m._merge != "both"]
        assert (m.n_type == m.n_cells_y).all()
        assert np.allclose(m.pct, m.top1.str.extract(r"\(([\d.]+)%\)")[0].astype(float), atol=0.051)
        inputs[str(c["assign"])] = sha256(c["assign"])
        out.append(t_all.assign(organism=org))
    cols = ["organism", "method", "reference", "absent_type", "predicted_label", "n_cells", "n_type", "pct"]
    res = pd.concat(out)
    # default (cutoff 0 only) keeps the original destinations.tsv layout; other cutoffs add a cutoff column
    if list(cutoffs) == [0.0]:
        res = res[cols].sort_values(cols[:4] + ["pct"], ascending=[True] * 4 + [False])
    else:
        cols = ["cutoff"] + cols
        res = res[cols].sort_values(cols[:5] + ["pct"], ascending=[True] * 5 + [False])
    res.to_csv(out_dir / "destinations.tsv", sep="\t", index=False, float_format="%.4g")
    return inputs


def plot(out_dir=HERE):
    sys.path.insert(0, str(HERE.parent.parent))
    import figstyle as fs
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.patches import Rectangle
    from matplotlib.lines import Line2D

    dest = pd.read_csv(out_dir / "destinations.tsv", sep="\t")
    if "cutoff" in dest:
        dest = dest[dest.cutoff == 0].drop(columns="cutoff")
    con = pd.concat([pd.read_csv(c["contam"], sep="\t").query("organism == @org and cutoff == 0")
                     for org, c in ORGS.items()])
    # mean over the three classifiers of the percent of a type's cells given each label
    mean = (dest.pivot_table(index=["organism", "reference", "absent_type"], columns=["method", "predicted_label"],
                             values="pct", fill_value=0).T.groupby(level="predicted_label").sum().T / len(METHODS))
    keep = [c for c in mean.columns if (mean[c] >= MIN_PCT).any()]

    def family_key(lab):
        order = ["Non-neuron", "Vascular", "VLMC", "Endothelial", "Pericyte", "SMC", "Microglia", "Astrocyte",
                 "Oligodendrocyte", "Neuron", "GABAergic", "PVALB", "VIP", "SNCG", "PAX6", "LAMP5", "SST",
                 "Cortical glutamatergic", "L2/3-6 IT", "L5 ET", "L6b", "Cajal-Retzius cell"]
        return order.index(lab) if lab in order else len(order)
    keep = sorted(keep, key=family_key)
    mat = mean[keep].assign(Other=100 - mean[keep].sum(1))
    rows = []
    for org in ORGS:
        m = mat.loc[org]
        # rows: absent types grouped by lineage (TYPE_ORDER), references by display name within a type
        types = set(dest[dest.organism == org].absent_type)
        assert types <= set(TYPE_ORDER[org]), types - set(TYPE_ORDER[org])
        for t in [x for x in TYPE_ORDER[org] if x in types]:
            for ref in sorted(m.loc[(slice(None), t), :].index.get_level_values(0), key=lambda r: REF_NAMES[r]):
                rows.append((org, ref, t))
    M = mat.loc[rows].to_numpy()
    n_h = sum(r[0] == "homo_sapiens" for r in rows)

    row_h, top, bottom = 0.15, 1.25, 0.62
    W = fs.FULL_W
    gap = 0.34
    H = top + len(rows) * row_h + gap + bottom
    lab_w, hm_w, dot_w = 2.5, 0.2 * M.shape[1], 1.05
    x_hm = lab_w
    x_dot = x_hm + hm_w + 0.2
    assert x_dot + dot_w <= W - 0.05, (x_dot + dot_w, W)
    fig = plt.figure(figsize=(W, H))
    cmap = LinearSegmentedColormap.from_list("w2b", ["#FFFFFF", "#08306B"])
    axes = []
    blocks = [(0, n_h, "Human"), (n_h, len(rows), "Mouse")]
    y_top = H - top
    for b, (i0, i1, name) in enumerate(blocks):
        nr = i1 - i0
        y0 = y_top - nr * row_h
        ax = fig.add_axes([x_hm / W, y0 / H, hm_w / W, nr * row_h / H])
        ax.imshow(M[i0:i1], cmap=cmap, vmin=0, vmax=100, aspect="auto", interpolation="nearest")
        sub = rows[i0:i1]
        for (y, x), v in np.ndenumerate(M[i0:i1]):
            if v >= 10:
                ax.text(x, y, f"{v:.0f}", ha="center", va="center", fontsize=fs.TXT,
                        color="white" if v >= 55 else "black")
        # outline each row's top receiving label (the label whose contamination is plotted on the right)
        tops = M[i0:i1, :-1].argmax(1)
        for y, x in enumerate(tops):
            ax.add_patch(Rectangle((x - 0.5, y - 0.5), 1, 1, fill=False, lw=1.0, ec="#D55E00"))
        ax.set_yticks(range(nr), [REF_NAMES[r] for _, r, _ in sub])
        ax.set_xticks(range(M.shape[1]))
        if b == 0:
            ax.xaxis.tick_top()
            ax.set_xticklabels([LABEL_NAMES.get(c, c) for c in list(mat.columns)], rotation=90, ha="center")
        else:
            ax.set_xticklabels([])
            ax.tick_params(axis="x", length=0)
            ax.set_xlabel("Mean percent of the type's cells given each label", fontsize=fs.TXT)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(axis="y", length=0)
        # absent-type group labels and separators
        prev = None
        for y, (_, _, t) in enumerate(sub):
            if t != prev:
                if y > 0:
                    ax.axhline(y - 0.5, color="black", lw=0.8)
                k = sum(1 for r in sub if r[2] == t)
                fig.text(0.04 / W, (y_top - (y + k / 2) * row_h) / H, TYPE_NAMES.get(t, t), fontsize=fs.TXT,
                         va="center", ha="left", fontweight="bold")
                prev = t
        fig.text(0.04 / W, (y_top + 0.06) / H, name, fontsize=fs.AX, fontweight="bold", va="bottom", ha="left")
        # contamination: share of all calls of the outlined label (every query) whose author type the reference lacks
        dx = fig.add_axes([x_dot / W, y0 / H, dot_w / W, nr * row_h / H])
        for y, ((org, ref, t), x) in enumerate(zip(sub, tops)):
            lab = mat.columns[x]
            for k, meth in enumerate(METHODS):
                v = con[(con.organism == org) & (con.reference == ref) & (con.method == meth) &
                        (con.predicted_label == lab)].pct_absent
                if len(v):
                    dx.plot(v.iloc[0], y + (k - 1) * 0.22, "o", ms=3.2, color=fs.METHOD_COLORS[meth], mec="none")
        dx.set_ylim(nr - 0.5, -0.5)
        dx.set_xlim(0, 100)
        dx.set_yticks([])
        dx.set_xticks([0, 50, 100])
        dx.grid(axis="x", lw=0.5, alpha=0.4)
        for y in range(1, nr):
            if sub[y][2] != sub[y - 1][2]:
                dx.axhline(y - 0.5, color="black", lw=0.8)
        dx.spines["left"].set_visible(False)
        if b == 0:
            dx.tick_params(labelbottom=False)
        else:
            dx.set_xlabel("Missing-type\ncalls (%)", fontsize=fs.TXT)
        axes += [ax, dx]
        y_top = y0 - gap
    fig.legend(handles=[Line2D([], [], color=fs.METHOD_COLORS[m], marker="o", ls="", ms=4, label=fs.METHOD_NAMES[m])
                        for m in METHODS], loc="upper right", bbox_to_anchor=(1 - 0.02 / W, 1 - 0.1 / H), ncol=1,
               borderaxespad=0, handletextpad=0.2, columnspacing=0.8)
    qa = fs.save(fig, out_dir / "fig_absent_type_destinations.png", qa_json=out_dir / "fig_layout_qa.json", title_axes=[])
    return qa


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--plot_only", action="store_true", help="redraw the figure from destinations.tsv")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--ref_size", default="100", help="reference cells per type (ref_<n>); default 100")
    p.add_argument("--cutoffs", default="0", help="comma-separated confidence thresholds; default 0. With more than 0, "
                   "destinations.tsv gains a cutoff column (calls with confidence <= cutoff become 'unknown')")
    p.add_argument("--out_dir", type=Path, default=HERE, help="output folder; default this script's folder")
    a = p.parse_args()
    global ORGS
    ORGS = orgs(a.ref_size)
    cutoffs = [float(c) for c in a.cutoffs.split(",")]
    assert 0.0 in cutoffs, "cutoff 0 is required (the figure and the cross-check use it)"
    a.out_dir.mkdir(parents=True, exist_ok=True)
    HERE_OUT = a.out_dir
    mf = HERE_OUT / "manifest.json"
    m = json.load(open(mf)) if mf.exists() else {}
    if not a.plot_only:
        m["extract"] = {"timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
                        "inputs_sha256": extract(a.threads, a.ref_size, cutoffs, HERE_OUT)}
        json.dump(m, open(mf, "w"), indent=1)
    plot(HERE_OUT)
    me = Path(__file__).resolve()
    figins = [HERE_OUT / "destinations.tsv", HERE.parent.parent / "figstyle.py", HERE.parent.parent / "manuscript_palette.tsv"] + \
             [c["contam"] for c in ORGS.values()]
    m.update({
        "script": str(me), "script_sha256": sha256(me), "command": " ".join(sys.argv),
        "data_version": data_version(a.ref_size), "cutoffs": cutoffs,
        "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
        "plot_inputs_sha256": {str(f): sha256(f) for f in figins},
        "outputs_sha256": {f: sha256(HERE_OUT / f) for f in ["destinations.tsv", "fig_absent_type_destinations.png"]},
    })
    json.dump(m, open(mf, "w"), indent=1)


if __name__ == "__main__":
    main()
