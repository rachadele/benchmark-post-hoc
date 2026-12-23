"""Grid figure of the QC and annotation literature survey (Supplementary Note 1, Tables S1 to S4).

Parses the four markdown survey tables (survey_tables_source.md: Supplementary Note 1 of
sc-manuscript/supplement.md at commit 0ccaa5a, before the tables were replaced by this figure, plus the
Ma et al. 2022 row added 2026-11-02), writes the
long table survey_long.tsv, draws fig_qc_annotation_survey.png and writes manifest.json.
Cell values: "yes", "no", "not reported"; any other free text is mapped to "yes" (it states a
method was used) and kept verbatim in the original_text column.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import MANUSCRIPT_DIR  # noqa: E402  (config/paths.env)
import datetime
import hashlib
import json
import os
import re
import subprocess
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

MS = MANUSCRIPT_DIR
SUPP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "survey_tables_source.md")  # tables as of sc-manuscript 0ccaa5a
PROVENANCE = [f"{MS}/documents/survey_table_verification.tsv"]
TABLES = {"S1": ("Human", "QC"), "S2": ("Mouse", "QC"),
          "S3": ("Human", "Annotation"), "S4": ("Mouse", "Annotation")}
SHORT = {"Counts/genes": "Counts/genes", "Mitochondrial": "Mitochondrial", "Doublets": "Doublets",
         "Ambient RNA": "Ambient RNA", "Clustering": "Cluster removal", "Markers": "Markers",
         "Label transfer": "Label transfer", "Hierarchy": "Hierarchy", "Spatial": "Spatial",
         "Custom refinement": "Custom refinement"}
LEVELS = ["yes", "no", "not reported"]
COLORS = {"yes": "#0072B2", "no": "#D55E00", "not reported": "#E8E8E8"}  # Okabe-Ito blue and vermillion, CVD safe
# long experiment names in the tables, shortened for row labels only (TSV keeps the original)
EXP_SHORT = {"Transcriptomic cytoarchitecture": "cytoarchitecture",
             "Primary motor cortex atlas": "MOp atlas",
             "Isocortex and hippocampal taxonomy": "CTX-HPF taxonomy"}


def parse_tables(path):
    lines = open(path).read().splitlines()
    rows = []
    for i, ln in enumerate(lines):
        m = re.match(r"^### Table (S[1-4]):", ln)
        if not m:
            continue
        organism, kind = TABLES[m.group(1)]
        j = i + 1
        while not lines[j].startswith("|"):
            j += 1
        header = [c.strip() for c in lines[j].strip("|").split("|")]
        j += 2  # skip separator
        while j < len(lines) and lines[j].startswith("|"):
            cells = dict(zip(header, [c.strip() for c in lines[j].strip("|").split("|")]))
            for item in header[3:]:
                rows.append({"table": m.group(1), "organism": organism, "role": cells["Role"],
                             "citation_key": cells["Citation"].strip("[]@"),
                             "experiments": cells["Experiments"], "category": kind,
                             "item": item, "original_text": cells[item]})
            j += 1
    return pd.DataFrame(rows)


def to_value(text):
    t = text.strip().lower()
    if t in LEVELS:
        return t, "exact"
    if t.startswith("not reported") or t in {"nr", "n/a", "na"}:
        return "not reported", "free text"
    if re.match(r"^no\b", t):
        return "no", "free text"
    return "yes", "free text"  # free text names a method or threshold that was used


def short_name(key):
    m = re.match(r"^([a-z]+)[A-Z0-9].*?(\d{4})[a-z]?$", key)
    return f"{m.group(1).capitalize()} {m.group(2)}"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    df = parse_tables(SUPP)
    df[["value", "mapping"]] = df["original_text"].apply(lambda s: pd.Series(to_value(s)))
    df["study"] = df["citation_key"].map(short_name)
    df["item_short"] = df["item"].map(SHORT)
    assert len(df) == 20 * 10, len(df)  # 19 studies at 0ccaa5a plus Ma et al. 2022
    cols = ["organism", "role", "study", "citation_key", "experiments", "category", "item",
            "item_short", "value", "original_text", "mapping", "table"]
    df[cols].to_csv(f"{HERE}/survey_long.tsv", sep="\t", index=False)

    # row order: human then mouse; queries then references; alphabetical within
    # experiment names that only repeat author-year (e.g. Ling-2024) are dropped from the label
    exp = [EXP_SHORT.get(e, e) for e in df["experiments"]]
    df["row"] = [s if e.replace("-", " ") == s else f"{s}, {e}" for s, e in zip(df["study"], exp)]
    df["row"] += df["role"].map({"Reference": " (ref.)", "Query": ""})
    order = (df.drop_duplicates("row")
             .assign(o=lambda d: d["organism"].map({"Human": 0, "Mouse": 1}),
                     r=lambda d: d["role"].map({"Query": 0, "Reference": 1}))
             .sort_values(["o", "r", "study", "experiments"]))
    rows = order["row"].tolist()
    items = list(dict.fromkeys(df.loc[df.category == "QC", "item"])) + \
        list(dict.fromkeys(df.loc[df.category == "Annotation", "item"]))
    mat = (df.assign(code=df["value"].map(LEVELS.index))
           .pivot(index="row", columns="item", values="code").loc[rows, items])
    n_combo = df.pivot(index="row", columns="item", values="value").drop_duplicates().shape[0]

    L, R = 0.44, 0.94
    fig, ax = plt.subplots(figsize=(fs.FULL_W, 184 * fs.MM))
    ax.imshow(mat.values, cmap=ListedColormap([COLORS[v] for v in LEVELS]), vmin=0, vmax=2,
              aspect="auto", interpolation="none")
    ax.set_xticks(range(len(items)), [SHORT[i] for i in items], rotation=90, ha="center", va="bottom")
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(rows)), rows)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks([x + 0.5 for x in range(len(items) - 1)], minor=True)
    ax.set_yticks([y + 0.5 for y in range(len(rows) - 1)], minor=True)
    ax.grid(which="minor", color="white", lw=1.5)
    ax.tick_params(which="minor", length=0)
    n_qc = (df.drop_duplicates("item").category == "QC").sum()
    n_hs = (order.organism == "Human").sum()
    ax.axvline(n_qc - 0.5, color="black", lw=1.5)
    ax.axhline(n_hs - 0.5, color="black", lw=1.5)
    # yes counts per item, below each column, split by organism
    for x, it in enumerate(items):
        sub = df[df.item == it]
        ax.text(x, len(rows) - 0.1, str((sub.value == "yes").sum()),
                ha="center", va="top", fontsize=fs.TXT)
    ax.text(-0.6, len(rows) - 0.1, f"studies using (of {len(rows)})", ha="right", va="top", fontsize=fs.TXT)
    for y0, n, lab in ((0, n_hs, "Human"), (n_hs, len(rows) - n_hs, "Mouse")):
        ax.text(len(items) - 0.4, y0 + n / 2 - 0.5, lab, rotation=270, ha="left",
                va="center", fontsize=fs.AX)
    ax.set_xlim(-0.5, len(items) - 0.5)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    fig.legend(handles=[Patch(fc=COLORS[v], ec="0.5", lw=0.5, label=v) for v in LEVELS],
               loc="lower center", ncol=3, bbox_to_anchor=(0.6, 0.0), handlelength=1.2)
    fig.subplots_adjust(left=L, right=R, top=0.74, bottom=0.10)
    fig.text(L + (R - L) * n_qc / len(items) / 2, 0.985, "QC", ha="center", va="top",
             fontsize=fs.AX, fontweight="bold")
    fig.text(L + (R - L) * (n_qc + (len(items) - n_qc) / 2) / len(items), 0.985, "Annotation",
             ha="center", va="top", fontsize=fs.AX, fontweight="bold")
    png = f"{HERE}/fig_qc_annotation_survey.png"
    qa = fs.save(fig, png, qa_json=f"{HERE}/fig_qc_annotation_survey_layout_qa.json")

    commit = subprocess.run(["git", "-C", MS, "log", "-1", "--format=%h %cI", "0ccaa5a"],
                            capture_output=True, text=True).stdout.strip()
    now = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
    man = {"script": os.path.abspath(__file__), "script_sha256": sha(__file__),
           "command": "python qc_annotation_survey.py", "timestamp": now,
           "data_version": f"Supplementary Note 1 tables, sc-manuscript commit {commit}, plus Ma et al. 2022 row (2026-11-02)",
           "inputs": {p: {"sha256": sha(p), "mtime": datetime.datetime.fromtimestamp(
               os.path.getmtime(p)).isoformat(timespec="seconds"),
               "role": "parsed" if p == SUPP else "provenance (not parsed)"}
               for p in [SUPP] + PROVENANCE},
           "outputs": {f"{HERE}/{f}": sha(f"{HERE}/{f}") for f in
                       ["survey_long.tsv", "fig_qc_annotation_survey.png"]},
           "counts": {"studies": len(rows), "items": len(items),
                      "free_text_mapped": int((df.mapping == "free text").sum()),
                      "distinct_combinations": int(n_combo),
                      **{v: int((df.value == v).sum()) for v in LEVELS}},
           "layout_qa": qa}
    json.dump(man, open(f"{HERE}/manifest.json", "w"), indent=1)
    print(json.dumps(man["counts"]))


if __name__ == "__main__":
    main()
