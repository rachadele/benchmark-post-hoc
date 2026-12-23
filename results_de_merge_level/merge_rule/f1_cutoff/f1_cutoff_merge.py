#!/usr/bin/env python3
"""F1-cutoff merge rule, sensitivity over cutoffs, human and mouse (Rachel, 2026-12-11: "ok").

Rule: for cutoff c, take the label with the lowest deployed F1 below c and merge it with its closest same-family
label, i.e. the label its author cells are most often called by the classifier (largest off-diagonal share, per
sample, then mean per study, then mean across studies; cells never pooled). Recompute F1 of the merged label with
merge_rule.f1_table (per sample) and merge_rule.study_avg (per study, then across studies). Repeat until every label
has F1 >= c or the label has no same-family partner it is called as (share > 0). Families are never merged.
Partners must have author cells; types without author cells are listed as untestable and never merged.

Data: whole_cortex reference, scVI RF, 500 cells per type, cutoff 0 (cached per-sample counts). No prediction files.
Precision and recall: same averaging; precision is dropped (not set to 0) in samples with no cells predicted as the
label, and the number of such samples is reported.
CL terms: CL ids from the rename tables; hierarchy from the OLS4 API (<= 1 request per second, cached on disk).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I f1_cutoff_merge.py
"""
import datetime as dt
import hashlib
import importlib.util
import json
import os
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MR = os.path.dirname(HERE)
BPH = os.path.dirname(os.path.dirname(MR))
_spec = importlib.util.spec_from_file_location("merge_rule", f"{MR}/merge_rule.py")
mr = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mr)

ASSETS = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev/assets"
CMAP_MM = "/space/grp/rschwartz/rschwartz/annotation-benchmark/meta/census_map_mouse_author.tsv"
SETS = {
    "human": dict(counts=f"{MR}/counts_scvi_rf_500.tsv.gz", rename=f"{ASSETS}/rename_cells_homo_sapiens.tsv",
                  typemap=f"{MR}/noise_floor_family/type_family.tsv"),
    "mouse": dict(counts=f"{BPH}/results_de_merge_level/merge_rule_mouse/counts_mouse_scvi_rf_500.tsv.gz",
                  rename=f"{ASSETS}/rename_cells_mus_musculus.tsv", typemap=CMAP_MM),
}
CHECK_TSV = f"{MR}/family_groups/family_members.tsv"
CHECK = {("human", "Pericyte"): 0.47, ("human", "SMC"): 0.61, ("human", "Endothelial"): 0.66,
         ("human", "L6b"): 0.70, ("human", "VLMC"): 0.92, ("mouse", "Macrophage"): 0.05,
         ("mouse", "Microglia"): 0.68}
DEPLOYED = "whole_cortex"
CUTOFFS = [0.6, 0.65, 0.7, 0.75, 0.8]
OLS = "https://www.ebi.ac.uk/ols4/api/ontologies/cl"
CL_CACHE = f"{HERE}/ols_cache.json"
STEPS_TSV, SUM_TSV, UNT_TSV = f"{HERE}/f1_cutoff_steps.tsv", f"{HERE}/f1_cutoff_summary.tsv", f"{HERE}/untestable.tsv"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def type_table(org, cfg):
    """benchmark type -> family_cell_type, own CL id and label (rename table), family CL id."""
    rn = pd.read_csv(cfg["rename"], sep="\t")
    if org == "human":
        tm = pd.read_csv(cfg["typemap"], sep="\t")[["benchmark_type", "subclass_cell_type"]]
        r = rn.drop_duplicates("subclass_cell_type")
        j = tm.merge(r, on="subclass_cell_type").rename(columns={"benchmark_type": "type"})
    else:
        cm = pd.read_csv(cfg["typemap"], sep="\t")[["author_cell_type", "subclass"]]
        j = cm.merge(rn, on="author_cell_type").drop_duplicates(["subclass", "family_cell_type"])
        j = j.rename(columns={"subclass": "type"})
    assert not j.type.duplicated().any(), "type maps to more than one family"
    return j[["type", "subclass_cell_type", "subclass_cell_type_uri", "class_cell_type", "class_cell_type_uri",
              "family_cell_type", "family_cell_type_uri"]].set_index("type")


def hier(per_sample, val):
    """per-sample frame with columns study, val -> mean per study, then across studies."""
    s = per_sample.groupby("study")[val].mean().dropna()
    return (s.mean() if len(s) else np.nan), len(s)


def f1(c, group):
    """F1, precision, recall of one label, per sample (merge_rule.f1_table: samples with author cells of the label),
    then per study, then across studies. Precision is undefined in a sample with no cells predicted as the label;
    such samples are dropped from the precision mean only (their F1 is 0 and recall 0, and both are kept)."""
    t = mr.f1_table(c, set(), [tuple(group)])
    t["precision"] = (t.tp / t.npd).where(t.npd > 0)
    t["recall"] = t.tp / t.nt
    out = {}
    for k in ("f1", "precision", "recall"):
        v, _ = mr.study_avg(t.dropna(subset=[k]), k, ["group"])
        out[k] = float(v[k].iloc[0]) if len(v) else np.nan
    out["n_samples"], out["n_samples_no_pred"] = len(t), int((t.npd == 0).sum())
    return out


def shares(c, group, labels):
    """share of the group's author cells called each other label: per sample, then per study, then across."""
    a = c[c.author_subclass.isin(group)]
    n = a.groupby(["study", "query"]).n.sum()
    n = n[n > 0]
    out = {}
    for lab, mem in labels.items():
        hit = a[a.predicted_subclass.isin(mem)].groupby(["study", "query"]).n.sum().reindex(n.index, fill_value=0)
        ps = (hit / n).rename("share").reset_index()
        out[lab] = hier(ps, "share")[0]
    return out


def run_org(org, c, tt):
    fam = tt.family_cell_type.to_dict()
    with_cells = c.groupby("author_subclass").n.sum()
    types = [t for t in tt.index if with_cells.get(t, 0) > 0]
    untest = [dict(organism=org, type=t, family_cell_type=fam[t], note="no author cells, whole_cortex")
              for t in tt.index if t not in types]
    base = {t: f1(c, (t,)) for t in types}
    base_f1 = {t: v["f1"] for t, v in base.items()}
    steps, summ = [], []
    for cut in CUTOFFS:
        labels = {t: (t,) for t in types}  # label name -> members
        F = dict(base_f1)
        P = dict(base)
        stuck, k = set(), 0
        while True:
            low = sorted([l for l in labels if F[l] < cut and l not in stuck], key=lambda l: (F[l], l))
            if not low:
                break
            A = low[0]
            fa = fam[labels[A][0]]
            sib = {l: m for l, m in labels.items() if l != A and fam[m[0]] == fa}
            allsh = shares(c, labels[A], {l: m for l, m in labels.items() if l != A})
            top_any = max(allsh, key=lambda l: (allsh[l], l)) if allsh else None
            sh = {l: allsh[l] for l in sib}
            k += 1
            if not sh or max(sh.values()) <= 0:
                stuck.add(A)
                steps.append(dict(cutoff=cut, organism=org, step=k, family_cell_type=fa, type_merged=A,
                                  partner="none", share_called_partner=np.nan, f1_type_before=F[A],
                                  f1_partner_before=np.nan, f1_merged=np.nan, **pr(P[A], "type"),
                                  **pr(None, "partner"), **pr(None, "merged"),
                                  top_label_any_family=top_any, share_top_any_family=allsh.get(top_any, np.nan),
                                  note="no same-family partner" if not sh else "never called a same-family label"))
                continue
            B = max(sh, key=lambda l: (sh[l], l))
            new = tuple(sorted(labels[A] + labels[B]))
            name = " + ".join(new)
            pm = f1(c, new)
            fm = pm["f1"]
            steps.append(dict(cutoff=cut, organism=org, step=k, family_cell_type=fa, type_merged=A, partner=B,
                              share_called_partner=sh[B], f1_type_before=F[A], f1_partner_before=F[B],
                              f1_merged=fm, **pr(P[A], "type"), **pr(P[B], "partner"), **pr(pm, "merged"),
                              top_label_any_family=top_any,
                              share_top_any_family=allsh.get(top_any, np.nan), note=""))
            for l in (A, B):
                labels.pop(l)
                F.pop(l)
                P.pop(l)
            P[name] = pm
            stuck.discard(B)
            labels[name], F[name] = new, fm
        merged = [l for l in labels if len(labels[l]) > 1]
        below = [f"{l} ({F[l]:.2f})" for l in labels if F[l] < cut]
        for l in merged or [None]:
            summ.append(dict(cutoff=cut, organism=org, merged_group=l or "none",
                             family_cell_type=fam[labels[l][0]] if l else "",
                             n_members=len(labels[l]) if l else 0, final_f1=F[l] if l else np.nan,
                             final_precision=P[l]["precision"] if l else np.nan,
                             final_recall=P[l]["recall"] if l else np.nan,
                             members_before="; ".join(f"{m} F1 {base[m]['f1']:.2f} P {base[m]['precision']:.2f} "
                                                      f"R {base[m]['recall']:.2f}" for m in labels[l]) if l else "",
                             n_steps=k, labels_still_below_cutoff="; ".join(below) or "none"))
    return base_f1, steps, summ, untest


def pr(v, tag):
    if v is None:
        return {f"precision_{tag}": np.nan, f"recall_{tag}": np.nan, f"n_samples_no_pred_{tag}": np.nan}
    return {f"precision_{tag}": v["precision"], f"recall_{tag}": v["recall"],
            f"n_samples_no_pred_{tag}": v["n_samples_no_pred"]}


# ---------- Cell Ontology ----------
# types with no CL id in the rename table: Allen mouse taxonomy terms in CL found by OLS label search (2026-12-11).
# No subclass-level CA1-ProS term exists; its cluster CA1-ProS Glut_1 (parent hippocampal CA1-3 neuron) stands in.
MANUAL_CL = {"CA3": ("CL:4300057", "CA3 Glut hippocampal CA1-3 neuron (Mmus)"),
             "CA1-ProS": ("CL:4300499", "CA1-ProS Glut_1 hippocampal CA1-3 neuron (Mmus), cluster level"),
             "CA2-IG-FC": ("CL:4300065", "CA2-FC-IG Glut hippocampal CA1-3 neuron (Mmus)")}


class Ols:
    def __init__(self):
        self.cache = json.load(open(CL_CACHE)) if os.path.exists(CL_CACHE) else {}
        self.last, self.n = 0.0, 0

    def get(self, url):
        if url in self.cache:
            return self.cache[url]
        time.sleep(max(0.0, 1.05 - (time.time() - self.last)))
        req = urllib.request.Request(url, headers={"User-Agent": "cl-lookup-script", "Accept": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                d = json.load(r)
        except Exception:
            time.sleep(5)
            with urllib.request.urlopen(req, timeout=30) as r:
                d = json.load(r)
        self.last, self.n = time.time(), self.n + 1
        self.cache[url] = d
        json.dump(self.cache, open(CL_CACHE, "w"))
        return d

    def term_url(self, curie):
        iri = "http://purl.obolibrary.org/obo/" + curie.replace(":", "_")
        return f"{OLS}/terms/" + urllib.parse.quote(urllib.parse.quote(iri, safe=""), safe="")

    def label(self, curie):
        return self.get(self.term_url(curie))["label"]

    def ancestors(self, curie):
        """the term and its CL ancestors over is_a and part_of (OLS hierarchicalAncestors), {curie: label}."""
        out = {curie: self.label(curie)}
        d = self.get(self.term_url(curie) + "/hierarchicalAncestors?size=500")
        for t in d.get("_embedded", {}).get("terms", []):
            if t.get("obo_id", "").startswith("CL:"):
                out[t["obo_id"]] = t["label"]
        return out


def cl_for_group(members, fam_types, testable, tt, ols):
    """Candidate terms: the pipeline's subclass/class/family terms (rename table) and every CL term above all members.
    cover(term) = the family's types under it. Exact = cover equals the group; 'exact among types with author
    cells' = equal once untestable types are dropped. Else nearest broader = smallest cover containing the group."""
    ids, notes = {}, []
    for t in fam_types:
        u = tt.loc[t].subclass_cell_type_uri
        ids[t] = u if isinstance(u, str) and u.startswith("CL:") else MANUAL_CL.get(t, (None,))[0]
        if t in members and t in MANUAL_CL:
            notes.append(f"{t} -> {MANUAL_CL[t][0]} ({MANUAL_CL[t][1]}, OLS search)")
    anc = {t: ols.ancestors(ids[t]) for t in fam_types if ids[t]}
    cand = {}  # term -> (label, cover, source)
    for col in ("subclass_cell_type", "class_cell_type", "family_cell_type"):
        for t in fam_types:
            u = tt.loc[t][f"{col}_uri"]
            if isinstance(u, str) and u.startswith("CL:"):
                cov = frozenset(x for x in fam_types if u in (tt.loc[x].subclass_cell_type_uri,
                                                               tt.loc[x].class_cell_type_uri,
                                                               tt.loc[x].family_cell_type_uri))
                cand[u] = (tt.loc[t][col], cov, "pipeline rename table")
    if all(ids[m] for m in members):
        common = set.intersection(*(set(anc[m]) for m in members))
        lab = {x: l for m in members for x, l in anc[m].items()}
        for x in common:
            cov = frozenset(t for t in anc if x in anc[t])
            if x not in cand:
                cand[x] = (lab[x], cov, "CL hierarchy")
            else:  # union of pipeline and CL coverage
                cand[x] = (cand[x][0], cand[x][1] | cov, cand[x][2] + " + CL hierarchy")
    G = frozenset(members)
    sup = {x: v for x, v in cand.items() if G <= v[1]}

    def depth(x):
        return len(ols.ancestors(x)) if x.startswith("CL:") else 0
    for kind, test in (("exact", lambda v: v[1] == G), ("exact among types with author cells",
                                                         lambda v: (v[1] & testable) == G)):
        hit = [x for x, v in sup.items() if test(v)]
        if hit:
            m = min(len(sup[x][1]) for x in hit)
            hit = [x for x in hit if len(sup[x][1]) == m]
            # keep the most specific: drop terms that are ancestors of another hit; incomparable ties are all listed
            hit = sorted(x for x in hit if not any(y != x and y.startswith("CL:") and x in ols.ancestors(y)
                                                   for y in hit))
            x = hit[0]
            extra = sorted(sup[x][1] - G)
            return dict(cl_match=kind, cl_term=" | ".join(hit), cl_label=" | ".join(sup[h][0] for h in hit),
                        cl_source=" | ".join(sup[h][2] for h in hit),
                        nearest_broader="", nearest_broader_label="",
                        cl_note="; ".join(notes + ([f"also covers {', '.join(extra)} (no author cells)"] if extra else [])))
    if not sup:
        return dict(cl_match="no exact term", cl_term="", cl_label="", cl_source="", nearest_broader="",
                    nearest_broader_label="", cl_note="; ".join(notes + ["no common term"]))
    m = min(len(v[1]) for v in sup.values())
    x = max([x for x, v in sup.items() if len(v[1]) == m], key=lambda x: (depth(x), x))
    return dict(cl_match="no exact term", cl_term="", cl_label="", cl_source="", nearest_broader=x,
                nearest_broader_label=sup[x][0], cl_note="; ".join(notes + [f"{x} also covers "
                                                                       f"{', '.join(sorted(sup[x][1] - G))}"]))


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    chk = pd.read_csv(CHECK_TSV, sep="\t")
    steps, summ, unt, checks, tts = [], [], [], [], {}
    for org, cfg in SETS.items():
        c = pd.read_csv(cfg["counts"], sep="\t", dtype={"n": int})
        c = c[(c.reference == DEPLOYED) & (c.n > 0)]
        tt = type_table(org, cfg)
        tts[org] = tt
        base, s, m, u = run_org(org, c, tt)
        steps += s
        summ += m
        unt += u
        for (o, t), v in CHECK.items():
            if o == org:
                prev = chk[(chk.organism == org) & (chk.member == t)].f1_own.item()
                checks.append(dict(organism=org, type=t, f1_now=round(base[t], 4), f1_family_members_tsv=prev,
                                   task_value=v, match=abs(base[t] - prev) < 1e-3 and round(base[t], 2) == v))
    assert all(x["match"] for x in checks), checks

    ols = Ols()
    S = pd.DataFrame(summ)
    cl = []
    for r in S.itertuples():
        if r.merged_group == "none":
            cl.append(dict(cl_match="", cl_term="", cl_label="", cl_source="", nearest_broader="",
                           nearest_broader_label="", cl_note=""))
            continue
        tt = tts[r.organism]
        members = r.merged_group.split(" + ")
        fam_types = [t for t in tt.index if tt.loc[t].family_cell_type == r.family_cell_type]
        testable = frozenset(fam_types) - {u["type"] for u in unt if u["organism"] == r.organism}
        cl.append(cl_for_group(members, fam_types, testable, tt, ols))
    S = pd.concat([S, pd.DataFrame(cl)], axis=1)
    pd.DataFrame(steps).round(4).to_csv(STEPS_TSV, sep="\t", index=False)
    S.round(4).to_csv(SUM_TSV, sep="\t", index=False)
    pd.DataFrame(unt).to_csv(UNT_TSV, sep="\t", index=False)
    ins = [SETS[o][k] for o in SETS for k in ("counts", "rename", "typemap")] + [CHECK_TSV, f"{MR}/merge_rule.py"]
    outs = [STEPS_TSV, SUM_TSV, UNT_TSV, CL_CACHE]
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01; whole_cortex reference; scvi_rf; ref_500; cutoff 0; "
                               "relabel_2026-11-20 scoring; Cell Ontology via OLS4 (cached responses)",
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
               "ols_requests_this_run": ols.n, "checks": checks,
               "inputs_sha256": {p: sha(p) for p in ins}, "outputs_sha256": {p: sha(p) for p in outs}},
              open(f"{HERE}/manifest.json", "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
