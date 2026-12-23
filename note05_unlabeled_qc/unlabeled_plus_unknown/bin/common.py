"""Shared paths and helpers for the unlabeled_plus_unknown variant. No fallbacks: a missing input stops the script."""
import hashlib, sys
from pathlib import Path
import pandas as pd

OUT = Path(__file__).resolve().parent.parent
WS = OUT.parent.parent.parent
GD = WS / "get_gemma_data.nf"
AB = WS / "annotation-benchmark"
ORG = {"homo_sapiens": {"src": GD / "all_homo_sapiens_samples", "relabel": AB / "meta/relabel_homo_sapiens"},
       "mus_musculus": {"src": GD / "study_names_mouse.txt_author_true_process_samples_true", "relabel": AB / "meta/relabel_mus_musculus"}}
# benchmark query studies (sc-manuscript/documents/cell_counts/cell_counts_per_study.tsv lists the same human nine)
STUDIES = {"homo_sapiens": ["CMC", "GSE144136", "GSE157827", "GSE174332", "GSE180928.1", "GSE211870", "GSE237718", "Ling-2024", "Mathys-2023"],
           "mus_musculus": ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]}


def need(p):
    p = Path(p)
    if not p.exists(): sys.exit(f"ERROR: missing input {p}")
    return p


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def read_cta(org, study):
    return pd.read_csv(need(ORG[org]["src"] / f"cell_type_assignments/{study}.celltypes.tsv"), sep="\t",
                       dtype=str, keep_default_na=False)


def unknown_labels(org, study):
    """Author labels that the relabel table maps to subclass "unknown"."""
    r = pd.read_csv(need(ORG[org]["relabel"] / f"{study}_relabel.tsv"), sep="\t", dtype=str, keep_default_na=False)
    return set(r.loc[r.subclass.str.strip() == "unknown", "cell_type"].str.strip())
