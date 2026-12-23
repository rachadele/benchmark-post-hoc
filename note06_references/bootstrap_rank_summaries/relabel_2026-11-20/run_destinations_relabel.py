#!/usr/bin/env python3
"""Figure S5B numbers on the relabel rescore (human only, 500 reference cells per type, cutoff 0): runs
absent_type_destinations.extract unchanged, with the human summary and per-cell predictions pointed at
homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20 and relabel-author-markers-2026-11-20/merged_input.
extract() cross-checks against reference_coverage/ref500/absent_type_assignments.tsv (pre-relabel); passing means the
top destination and cell count of every (method, reference, missing type) are unchanged. Writes destinations.tsv and
manifest_destinations.json here. The figure is not redrawn."""
import hashlib, json, sys
from datetime import datetime
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, "/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note06_references/absent_type_destinations")
import absent_type_destinations as atd

o = atd.orgs("500")["homo_sapiens"]
o["summary"] = atd.SUMMARY / "homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20/100/dataset_id/SCT/gap_false"
o["pred"] = atd.RES / "relabel-author-markers-2026-11-20/merged_input/100/dataset_id/SCT/gap_false/ref_500/cutoff_0"
atd.ORGS = {"homo_sapiens": o}
inputs = atd.extract(threads=8, ref_size="500", out_dir=HERE)
me = Path(__file__).resolve()
src = Path(atd.__file__).resolve()
json.dump({"script": str(me), "script_sha256": atd.sha256(me), "uses": str(src), "uses_sha256": atd.sha256(src),
           "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
           "data_version": "census 2024-07-01; ref_500, cutoff 0, subclass; human homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20",
           "inputs_sha256": inputs, "output": str(HERE / "destinations.tsv"),
           "output_sha256": atd.sha256(HERE / "destinations.tsv")}, open(HERE / "manifest_destinations.json", "w"), indent=1)
