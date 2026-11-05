#!/usr/bin/env python
"""Merge shared-extractor report with this variant's derived features."""
import json

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0312"
with open(BASE + "/evidence.json") as fh:
    rep = json.load(fh)

rep["derived_features"] = {
    "note": ("Features computed by VAR0312_extractor.py + followup scripts (modified copy of the "
             "shared extractor; additions: ref-NM baseline, alt-read MD/cigar mismatch profiles, "
             "mate checks, insert sizes, +-150bp neighbour scan, duplicate-read identity)."),
    "tumor_ref_NM_distribution": {"0": 135, "1": 3, "2": 2, "3": 1},
    "tumor_ref_NM_median": 0.0,
    "tumor_alt_NM_distribution": {"2": 3},
    "normal_ref_NM_distribution": {"0": 60},
    "tumor_alt_mapq_values": [60, 60, 40],
    "tumor_alt_baseq_values": [37, 42, 37],
    "tumor_alt_insert_sizes": [277, 475, 500],
    "tumor_ref_insert_median": 427.0,
    "tumor_alt_mate_cover_locus": [False, False, False],
    "tumor_alt_mate_mapq": [60, 60, 60],
    "alt_reads_including_duplicate": 4,
    "alt_reads_all_reverse": True,
    "adjacent_co_mismatch": {
        "position": "chr14:81846097",
        "ref_base": "G",
        "alt_base_observed": "A",
        "ref_baseq": 42.0,
        "alt_read_baseq": 42.0,
        "read_MD_tags": ["100G0C46", "61G0C46", "25G0C74", "13G0C58"],
        "carried_by_reads": ["PRI 81845997", "PRI 81846072", "PRI 81846084", "DUP 81846036"],
        "co_mismatch_in_all_alt_reads": True,
        "reads_with_G>A_at_81846097_without_C>T": 0,
        "forward_reads_with_any_nonG_at_81846097": 0,
        "normal_reads_with_nonG_at_81846097": 0,
        "interpretation": ("reference GC(81846097-98) -> observed AT in every alt molecule; in "
                           "fragment orientation this is adjacent C>T + G>A, the classic CpG "
                           "double-deamination damage signature, seen only on reverse-strand reads"),
    },
    "neighbour_scan": "no other site within +-150bp where >=2 alt reads share a non-reference base (all other deviations are the reference-consensus base itself)",
    "ref_reads_with_NM_ge1_in_150bp_window": 6,
    "their_mismatch_positions_rel_to_candidate": [-47, 56, -20, -9, 37, -23, -20, -10, -8, 13],
}
with open(BASE + "/evidence.json", "w") as fh:
    json.dump(rep, fh, indent=2)
print("merged derived features into evidence.json")