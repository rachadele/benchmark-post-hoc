# Region-matched references in annotation-benchmark

Branch `region-matched-references` (worktree `/space/grp/rschwartz/rschwartz/annotation-benchmark-region-matched-references`): aa7e1ce (cherry-pick of 4918778), 075863d (region assignment, own-region scoring, mouse default). evaluation_summary.nf branch `region-matched-references`: 3c0c1ea0 (deployed-reference rule). Nothing pushed.

## Results

Unit tests passed 21 of 22 (`logs/pytest.log`). The failure, `test_maps_author_labels_when_provided`, also fails on main: `meta/author_cell_annotations/2025-01-30` is absent. All ten size-50 references were byte-identical to the validated cache (`regression/refs_sub50_vs_validated.tsv`). Region assignment matched for 211 of 211 samples. Only the override reasons differed. In the score test, only own-region pairs were scored.

manifest.json sha256: 7e1dd39deb4f64bc875f8b27163a194549d37bf159098ecf3a991276c3cd8757

## Open questions

Should this branch carry the L4 RSP-ACA census map row? We copied assign_regions.py and left the original in place.
