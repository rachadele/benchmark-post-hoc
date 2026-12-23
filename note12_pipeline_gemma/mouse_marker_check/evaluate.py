"""Check every mouse marker gene in the pipeline marker table (origin/subclassmerged-default, levels
subclass, class, family) against the label stats from label_stats.py, in the reference and the query,
(audit only: no replacement genes are proposed).

For a gene and its target label: off = highest OTHER label (named), by detection and by lognorm.
flag : another label has lognorm >= target, or detection >= target, or other detection > 0.5 x target.
good : detection in target >= 0.3, target lognorm above every other label, other detection <= 0.5 x target.
Writes current_markers_scored.tsv, flagged_markers.tsv (flagged in either dataset), marker_rows_without_label.tsv.
"""
import io, os, subprocess
import pandas as pd

OUT = os.path.dirname(os.path.abspath(__file__))
PIPE = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev"
BR = "origin/subclassmerged-default"
LEVELS = ["subclass", "class", "family"]
DS = ["ref", "query"]
show = lambda p: subprocess.run(["git", "-C", PIPE, "show", f"{BR}:{p}"], capture_output=True, text=True, check=True).stdout
mk = pd.read_csv(io.StringIO(show("assets/cell_type_markers.tsv")), sep="\t").query("organism == 'mus_musculus'")
ren = pd.read_csv(io.StringIO(show("assets/rename_cells_mus_musculus.tsv")), sep="\t")
labels = {l: set(ren[f"{l}_cell_type"].dropna()) for l in LEVELS}
explode = lambda m: m.assign(gene=m.markers.str.split(r",\s*")).explode("gene")
cur = explode(mk)[["level", "cell_type", "shortname", "gene"]]
short = {(r.level, r.cell_type): r.shortname for r in mk.itertuples()}

stats = {(d, l): (pd.read_csv(f"{OUT}/{d}_{l}_detection.tsv.gz", sep="\t", index_col=0),
                  pd.read_csv(f"{OUT}/{d}_{l}_lognorm.tsv.gz", sep="\t", index_col=0)) for d in DS for l in LEVELS}


def score(ds, level, label, gene):
    D, Lm = stats[(ds, level)]
    if label not in D.index:
        return {f"{ds}_status": "label absent"}
    if gene not in D.columns:
        return {f"{ds}_status": "gene absent"}
    d, l = D[gene], Lm[gene]
    do, lo = d.drop(label), l.drop(label)
    sh = lambda x: short.get((level, x), x)
    flag = (lo.max() >= l[label]) or (do.max() >= d[label]) or (do.max() > 0.5 * d[label])
    good = (d[label] >= 0.3) and (l[label] > lo.max()) and (do.max() <= 0.5 * d[label])
    return {f"{ds}_det": d[label], f"{ds}_det_off": do.max(), f"{ds}_det_off_label": sh(do.idxmax()),
            f"{ds}_ln": l[label], f"{ds}_ln_off": lo.max(), f"{ds}_ln_off_label": sh(lo.idxmax()),
            f"{ds}_flag": flag, f"{ds}_good": good, f"{ds}_status": "ok"}


def score_both(level, label, gene, **extra):
    r = dict(level=level, cell_type=label, shortname=short.get((level, label), label), gene=gene, **extra)
    for d in DS:
        r.update(score(d, level, label, gene))
    q = r.get("query_status")
    r["flag_any"] = bool(r.get("ref_flag", False) or r.get("query_flag", False))
    r["good_both"] = bool(r.get("ref_good", False) and (r.get("query_good", False) or q == "label absent"))
    r["query_checked"] = q == "ok"
    return r


pd.set_option("display.width", 250); pd.set_option("display.max_rows", 1000); pd.set_option("display.max_columns", 30)
cols = ["level", "shortname", "gene", "ref_det", "ref_det_off", "ref_det_off_label", "ref_ln", "ref_ln_off_label",
        "query_det", "query_det_off", "query_det_off_label", "query_ln", "query_ln_off_label", "flag_any", "good_both"]

# marker rows whose cell_type matches no pipeline label at that level (their genes still become heatmap columns)
orphan = mk[[ct not in labels[l] for ct, l in zip(mk.cell_type, mk.level)]][["level", "cell_type", "shortname", "markers"]]
orphan.to_csv(f"{OUT}/marker_rows_without_label.tsv", sep="\t", index=False)
print("== marker rows with no pipeline label\n", orphan.to_string(index=False))
print("== pipeline labels with no marker row:", {l: sorted(labels[l] - set(mk[mk.level == l].cell_type)) for l in LEVELS})

c = pd.DataFrame([score_both(r.level, r.cell_type, r.gene) for r in cur.itertuples() if r.cell_type in labels[r.level]])
c.round(3).to_csv(f"{OUT}/current_markers_scored.tsv", sep="\t", index=False)
print("== current\n", c.reindex(columns=cols).round(2).to_string(index=False))

f = c[c.flag_any].copy()
f["flagged_in"] = ["+".join(d for d in DS if r[f"{d}_flag"] == True) for _, r in f.iterrows()]
f["offending"] = ["; ".join(sorted({r[f"{d}_{k}_off_label"] for d in DS if r[f"{d}_flag"] == True for k in ("det", "ln")}))
                  for _, r in f.iterrows()]
f.round(3).to_csv(f"{OUT}/flagged_markers.tsv", sep="\t", index=False)
print("== flagged", len(f), "of", len(c))
print(f[["level", "shortname", "gene", "flagged_in", "offending"]].to_string(index=False))
