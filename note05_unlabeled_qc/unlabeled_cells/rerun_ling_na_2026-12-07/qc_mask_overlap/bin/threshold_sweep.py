#!/usr/bin/env python
"""Which QC threshold masks the author-unannotated cells while keeping the annotated ones?

Run: part of main.nf (nextflow run main.nf); standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/threshold_sweep.py
Works from the raw Gemma mex matrices, so it needs no pipeline output. Rules swept, each applied per sample:
  mad_nmads      pipeline-style two-sided MAD outlier on log1p UMIs OR log1p genes (qc_utils.is_outlier),
                 at a range of nmads (the pipeline uses 5 for both)
  mad_low_nmads  the same but flagging only the low side
  umi_floor      UMIs below a fixed floor
  gene_floor     detected genes below a fixed floor
Mito, the genes-vs-counts band and scrublet are left out: they need gene symbols or extra compute and
target other failure modes.

Scored samples: non-empty matrix and at least one author label. GSE199460.2 uses the barcode-matched GEO
author labels (27,920 CD31 ECs; see /space/grp/rschwartz/rschwartz/gemma-curation-agents/runs/GemmaCuration-651_GSE199460).
For each study and rule: caught = unannotated cells masked / all unannotated; lost = annotated cells
masked / all annotated. Outputs: results/threshold_sweep/threshold_sweep.tsv, manifest.json,
figures/threshold_sweep.png.
"""
import argparse, glob, os, subprocess, json, hashlib, datetime
from studies import add_organism_args, resolve
import scipy.io, pandas as pd, numpy as np
from scipy.stats import median_abs_deviation
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

CAVEAT = {}  # per-study notes shown in panel titles
NMADS = [0.5, 1, 1.5, 2, 2.5, 3, 4, 5]
UMI_FLOORS = [100, 200, 300, 500, 750, 1000, 1500, 2000, 3000]
GENE_FLOORS = [50, 100, 200, 300, 500, 750, 1000, 1500]
PIPELINE_NMADS = 5
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", help="tables + manifest (default: results/<organism>/threshold_sweep)")
ap.add_argument("--figdir", help="default: <outdir>/figures")
add_organism_args(ap)
args = ap.parse_args()
G, STUDIES = resolve(args)
args.outdir = args.outdir or f"{ROOT}/results/{args.organism}/threshold_sweep"
if hasattr(args, "figdir"): args.figdir = args.figdir or f"{args.outdir}/figures"
if hasattr(args, "qc_counts"): args.qc_counts = args.qc_counts or f"{ROOT}/qc_counts/{args.organism}"
OUT = args.outdir
FIG = args.figdir
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def mad_flags(v, nmads, low_only):
    med, mad = np.median(v), median_abs_deviation(v)
    low = v < med - nmads * mad
    return low if low_only else low | (v > med + nmads * mad)

manifest = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "caveats": CAVEAT,
            "skipped_samples": [], "inputs": {}}
rows = []
for s in STUDIES:
    ap = f"{G}/cell_type_assignments/{s}.celltypes.tsv"; manifest["inputs"][ap] = sha(ap)
    a = pd.read_csv(ap, sep="\t", dtype=str)
    flags = {}  # (rule, param) -> list of masked bool arrays per sample
    labs = []
    for d in sorted(glob.glob(f"{G}/mex/{s}/*/")):
        sid = os.path.basename(d.rstrip("/")).split("_")[0]
        X = scipy.io.mmread(f"{d}matrix.mtx.gz").tocsc()
        bc = pd.read_csv(f"{d}barcodes.tsv.gz", header=None)[0].astype(str)
        lab = bc.isin(a.loc[a["sample_id"] == sid, "cell_id"]).values
        if X.nnz == 0 or not lab.any():
            manifest["skipped_samples"].append(f"{s}/{sid}: " + ("empty matrix" if X.nnz == 0 else "no author labels"))
            continue
        for f in ("matrix.mtx.gz", "barcodes.tsv.gz"): manifest["inputs"][d + f] = sha(d + f)
        umi = np.asarray(X.sum(0)).ravel(); genes = np.diff(X.indptr)
        lu, lg = np.log1p(umi), np.log1p(genes)
        labs.append(lab)
        for n in NMADS:
            flags.setdefault(("mad_nmads", n), []).append(mad_flags(lu, n, False) | mad_flags(lg, n, False))
            flags.setdefault(("mad_low_nmads", n), []).append(mad_flags(lu, n, True) | mad_flags(lg, n, True))
        for fl in UMI_FLOORS: flags.setdefault(("umi_floor", fl), []).append(umi < fl)
        for fl in GENE_FLOORS: flags.setdefault(("gene_floor", fl), []).append(genes < fl)
        print(s, sid, "done", flush=True)
    lab = np.concatenate(labs)
    for (rule, param), fs in flags.items():
        m = np.concatenate(fs)
        rows.append({"study": s, "rule": rule, "param": param, "n_unannotated": int((~lab).sum()),
                     "n_annotated": int(lab.sum()), "unannotated_masked": int((m & ~lab).sum()),
                     "annotated_masked": int((m & lab).sum()),
                     "frac_unannotated_caught": (m & ~lab).sum() / (~lab).sum(),
                     "frac_annotated_lost": (m & lab).sum() / lab.sum()})

df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/threshold_sweep.tsv", sep="\t", index=False)
# code version comes from git; inputs outside the repo are tracked by sha256 above
git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
manifest["git_commit"] = git("rev-parse", "HEAD")
manifest["script_uncommitted_changes"] = bool(git("status", "--porcelain", "--", os.path.abspath(__file__)))
manifest["data_version"] = os.path.basename(G)  # Gemma download the inputs come from
json.dump(manifest, open(f"{OUT}/manifest.json", "w"), indent=1)

# figure: per study, fraction of unannotated cells caught vs fraction of annotated cells lost, one line per rule
styles = {"mad_nmads": ("#7570b3", "MAD two-sided (nmads)"), "mad_low_nmads": ("#1b9e77", "MAD low side (nmads)"),
          "umi_floor": ("#d95f02", "UMI floor"), "gene_floor": ("#e7298a", "gene floor")}
plt.rcParams.update({"font.size": 15})
fig, axes = plt.subplots(2, 4, figsize=(26, 13.5), sharex=True, sharey=True)
for ax, s in zip(axes.ravel(), STUDIES):
    t = df[df["study"] == s]
    for rule, (color, name) in styles.items():
        r = t[t["rule"] == rule].sort_values("frac_annotated_lost")
        ax.plot(r["frac_annotated_lost"], r["frac_unannotated_caught"], "o-", color=color, ms=6, lw=2.2, label=name)
    cur = t[(t["rule"] == "mad_nmads") & (t["param"] == PIPELINE_NMADS)].iloc[0]
    ax.plot(cur["frac_annotated_lost"], cur["frac_unannotated_caught"], "*", color="black", ms=20, zorder=5,
            label=f"UMI/genes part of current mask (nmads {PIPELINE_NMADS})")
    ax.plot([0, 1], [0, 1], ":", color="grey", lw=0.8)
    note = f" ({CAVEAT[s]})" if s in CAVEAT else ""
    ax.set_title(f"{s}\n{int(cur['n_unannotated']):,} unannotated / {int(cur['n_annotated']):,} annotated"
                 + ("\n" + note.strip() if note else ""), fontsize=16)
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02); ax.spines[["top", "right"]].set_visible(False)
for ax in axes[-1][:len(STUDIES) - 4]: ax.set_xlabel("annotated cells masked (lost)")
for ax in axes[0][len(STUDIES) - 4:]: ax.set_xlabel("annotated cells masked (lost)"); ax.xaxis.set_tick_params(labelbottom=True)
for ax in axes[:, 0]: ax.set_ylabel("unannotated cells masked (caught)")
h, l = axes[0, 0].get_legend_handles_labels()
for ax in axes.ravel()[len(STUDIES):]: ax.axis("off")
axes.ravel()[-1].legend(h, l, frameon=False, fontsize=16, loc="center")
fig.suptitle("Masking unannotated cells: fraction caught vs fraction of annotated cells lost, per QC rule", fontsize=19)
fig.tight_layout(); fig.savefig(f"{FIG}/threshold_sweep.png", dpi=200); plt.close(fig)
