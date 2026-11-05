#!/usr/bin/env python
import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0014/evidence.json"
d = json.load(open(p))
d["custom_checks"] = {
    "note": "From ad-hoc script VAR0014_extra.py (new script using bam_access helper; shared extractor NOT modified).",
    "tumor_site_counts_raw": {"covering_reads": 88, "alt_C": 10, "ref_T": 78},
    "tumor_alt_reads_dup_flagged": 1,
    "alt_read_nm_tags": {"n": 10, "NM1": 9, "NM2": 1,
        "interp": "NM=1 means the candidate C is the only mismatch on that read; NM=2 read has one additional mismatch"},
    "alt_read_positions_in_read": [115, 83, 83, 75, 69, 59, 57, 52, 17, 16],
    "alt_read_fragment_starts_all_distinct": True,
    "alt_read_cigar": "all M-only (no indels/softclip)",
    "neighborhood_window_pm15": {
        "tumor_nonref_beside_candidate": {"144395_C": 1, "144400_T": 1},
        "normal_nonref_beside_candidate": {"144402_A": 1, "144405_G": 1, "144413_A": 1, "144423_C": 1},
        "interp": "only isolated singleton mismatches in both samples; no clustered neighbor variant stack on alt reads"
    },
    "normal_site_counts_raw": {"covering_reads": 84, "alt_C": 0, "ref_T": 84}
}
json.dump(d, open(p, "w"), indent=2)
print("evidence.json updated with custom_checks")