#!/usr/bin/env python
"""Writes README.md, manifest.json and the run report from results/. Usage: write_docs.py REPORT_PATH"""
import sys, json, datetime, subprocess
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from common import *
R = OUT / "results"; N = pd.read_csv(need(R / "note5_old_vs_new.tsv"), sep="\t", dtype=str).set_index("quantity")
def ch(key):
    k = [q for q in N.index if q.startswith(key)]
    if len(k) != 1: sys.exit(f"ERROR: {key}: {k}")
    return N.old[k[0]], N.new[k[0]]
H, S = "homo_sapiens", "mus_musculus"
C = pd.read_csv(need(R / "counts.tsv"), sep="\t").query("group == 'unknown_mapped'").set_index("study")
Cf = pd.read_csv(need(R / "confidence_per_study.tsv"), sep="\t"); U = pd.read_csv(need(R / "unknown_mapped_confidence.tsv"), sep="\t")
F = pd.read_csv(need(R / H / "configuration_flags_per_study.tsv"), sep="\t").query("group == 'unknown_mapped_only' and rule == 'full_mask' and sample_aggregation == 'median'").set_index("study").pct
M = pd.read_csv(need(R / H / "mad_per_study.tsv"), sep="\t").query("grouping == 'new' and metric == 'combined'").set_index("study").auc
D = json.load(open(need(R / "confidence_manifest.json")))["checks"]; assert D["optimal_threshold_max_absdiff_vs_stored"] == 0 and D["mouse_control_join"]["left_only"] == D["mouse_control_join"]["right_only"] == 0
ps = {g: Cf[Cf.grouping == g][["pct_unlabeled_unknown_sample", "pct_labeled_unknown_sample"]].median() for g in ("old", "new")}
drawn = int(U[U.study == "GSE247339.2"].n_unknown_mapped_cells.iloc[0])
a = lambda k: "{} to {}".format(*ch(k)); mask = ch(f"{H}: unlabeled flagged by the configuration mask"); auc = ch(f"{H}: combined MAD AUC")
readme = f"""# Author-unlabeled cells with unknown-mapped labels added

## Aim
We tested whether counting cells whose author label maps to "unknown" as author-unlabeled changes the results of Supplementary Note 5 and Figure S4.

## Methods
Unknown-mapped cells were those whose label has subclass "unknown" in the relabel tables of `{AB}/meta`. We added them to the unlabeled group at each sample's native ratio, then ran `{AB}/predict` and `{AB}/score` with the settings behind Figure S4. MAD distances and Scrublet calls are computed per sample over all barcodes, so only group membership changed. Aggregation followed the existing analysis: AUC and optimal thresholds pooled cells within a study, whereas QC flag fractions were computed per sample, then study, then across studies. A per-sample version of the confidence results is in `{R}/confidence_per_study.tsv`. As a control we re-predicted GSE247339.2 with the current grouping.

## Results
Three studies contained such cells (`{R}/counts.tsv`): GSE144136 ({C.n_cells['GSE144136']:,}, "Mix"), GSE180928.1 ({C.n_cells['GSE180928.1']:,}, "Unclassified") and GSE247339.2 ({C.n_cells['GSE247339.2']:,}, "Unknown"). The human group therefore increased from four to six studies. The mouse group kept its seven, and only {drawn} unknown-mapped mouse cells were drawn into the query samples.

All old values matched the printed text (`{R}/note5_old_vs_new.tsv`), and the control reproduced the stored confidences. In human, the mean AUC of the combined MAD filter decreased from {auc[0]} to {auc[1]}, and the unlabeled cells flagged by the configuration mask decreased from {mask[0]}% to {mask[1]}%. The mask flagged {F['GSE144136']:.0f}% of unknown-mapped cells in GSE144136 and {F['GSE180928.1']:.0f}% in GSE180928.1, where the combined distance performed below chance (AUC {M['GSE180928.1']:.2f}). Classifier confidence changed less: mean AUCs ranged from {ch('Confidence AUC')[1]} (previously {ch('Confidence AUC')[0]}). Mouse results were almost unchanged. The rule of flagging 1% of labeled cells gave the same configuration cutoffs.

## Conclusion
The conclusions of Note 5 held. One statement needs new wording under the variant: the configuration flagged about a fifth, not a third, of human unlabeled cells. These results suggest that unknown-mapped cells often pass QC and were left untyped for other reasons.

## Figure
![Human studies](figures/unlabeled_plus_unknown_human.png)

Human author-unlabeled cells with unknown-mapped cells added. (A) AUC separating unlabeled from labeled cells by classifier confidence, combined MAD distance and doublet score. (B) Median percentage of a sample's cells flagged by the configuration mask. Each point is a study; diamonds are the two added studies. Dashed lines give the mean (A) or median (B) of the current four studies and solid lines that of all six. The dotted line marks chance. The added studies lowered the QC-based separation more than the confidence-based separation.
"""
(OUT / "README.md").write_text(readme); (OUT / "figures/caption_stub.txt").unlink(missing_ok=True)
g = lambda d, *x: subprocess.run(["git", "-C", str(d), *x], capture_output=True, text=True, check=True).stdout.strip()
fs_ = sorted(p for d in ("bin", "results", "figures", "scrublet/bin") for p in (OUT / d).rglob("*") if p.is_file() and "__pycache__" not in p.parts) + sorted(OUT.glob("*.sh")) + [OUT / "local.config", OUT / "README.md"]
json.dump({"timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
  "data_version": {"annotation-benchmark": g(AB, "rev-parse", "HEAD"), "annotation-benchmark_uncommitted_tracked_files": g(AB, "status", "--porcelain", "-uno").splitlines(), "benchmark-post-hoc": g(WS / "benchmark-post-hoc", "rev-parse", "HEAD"),
                   "census": "2024-07-01", "queries": {o: str(v["src"]) for o, v in ORG.items()}, "reference_caches": {"human": "knn-and-ma-et-al", "mouse": "census-map-fixes"}},
  "input_manifests": [str(p) for p in sorted(OUT.glob("results/**/*manifest.json"))] + [str(p) for p in sorted((OUT / "nf/queries").glob("*/manifest.json"))],
  "outputs": {str(p.relative_to(OUT)): {"sha256": sha(p), "modified": datetime.datetime.fromtimestamp(p.stat().st_mtime).astimezone().isoformat(timespec="seconds")} for p in fs_}}, open(OUT / "manifest.json", "w"), indent=1)
row = lambda t, k: "| {} | {} | {} |".format(t, *ch(k))
sh = lambda p: f"- `{p}` `{sha(p)}`"
report = f"""# Unlabeled plus unknown-mapped cells (Note 5 / Figure S4 variant)

**Ran:** counts, query builds, Scrublet, MAD flags, predict and score for three studies plus a mouse control. All passed. Old values matched the text; the control reproduced stored confidences.

**Verdict:** the conclusions held. "About a third" of unlabeled cells flagged becomes about a fifth in human. Mouse was almost unchanged, and the cutoffs were unchanged.

| Value | Old | New |
|---|---|---|
{row('Confidence AUC range', 'Confidence AUC')}
{row('Optimal threshold', 'Optimal confidence')}
{row('Unlabeled unknown at optimum, %', 'Unlabeled called')}
{row('Labeled unknown at optimum, %', 'Labeled called')}
{row('Human combined MAD AUC', f'{H}: combined MAD AUC')}
{row('Human mask, unlabeled %', f'{H}: unlabeled flagged by')}
{row('Human mask, labeled %', f'{H}: labeled flagged by')}
{row('Human doublets, unlabeled %', f'{H}: unlabeled doublets')}
{row('Human doublets, labeled %', f'{H}: labeled doublets')}

All values: `{R}/note5_old_vs_new.tsv`

**Manifest** (sha256; all files in `{OUT}/manifest.json`)
{sh(OUT / 'manifest.json')}
{sh(R / 'note5_old_vs_new.tsv')}
{sh(OUT / 'README.md')}
{sh(OUT / 'figures/unlabeled_plus_unknown_human.png')}

**Notes**
- The printed confidence values pool cells within a study. Per sample, unlabeled/labeled unknown went from {ps['old'].iloc[0]:.0f}/{ps['old'].iloc[1]:.0f}% to {ps['new'].iloc[0]:.0f}/{ps['new'].iloc[1]:.0f}%.
- My early runs contributed to `/cosmos` stalls (about 21:00 and 21:21); I stopped them and slowed the reads.
- `{OUT}/nf` holds the reference copy and work files.

**Open questions**
1. Should Note 5 count unknown-mapped cells as unlabeled (13 studies, not 11)?
2. Can `{OUT}/nf` be deleted?
"""
Path(sys.argv[1]).write_text(report); print(len(readme.split()), len(report.split()))
