#!/usr/bin/env python
"""VAR0020: merge derived features into evidence.json."""
import json

EV = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0020/evidence.json"
with open(EV) as f:
    ev = json.load(f)

ev["derived_features"] = {
    "note": "Extra reads-derived features computed by VAR0020_extra.py / "
            "VAR0020_followup.py / VAR0020_index.py in this directory; not labels.",
    "tumor_ref_end_dist_median": 17,
    "tumor_ref_end_dist_mean": 16.5,
    "tumor_ref_end_dist_lte5_count": 21,
    "tumor_ref_end_dist_lte5_frac": 0.244,
    "tumor_ref_end_dist_n": 86,
    "tumor_ref_nm_median": 0.0,
    "tumor_ref_nm_mean": 0.46,
    "alt_read_n_mate_pairs_same_query_name": 0,
    "alt_read_distinct_query_names": 11,
    "alt_read_cigars": ["all pure-M (85M-149M), no indels/soft-clips"],
    "neighborhood_tumor_minus5_to_plus5": {
        "79215469": "97 C",
        "79215470": "95 C",
        "79215471": "93 T / 1 C",
        "79215472": "94 T",
        "79215473": "98 C",
        "79215474": "11 A / 86 C",
        "79215475": "97 T",
        "79215476": "94 T / 1 C",
        "79215477": "95 T",
        "79215478": "96 C",
        "79215479": "95 T"
    },
    "neighborhood_normal_minus5_to_plus5": {
        "79215469": "52 C",
        "79215470": "51 C / 1 A",
        "79215471": "50 T",
        "79215472": "50 T",
        "79215473": "50 C",
        "79215474": "50 C",
        "79215475": "50 T / 2 G",
        "79215476": "53 T",
        "79215477": "55 T",
        "79215478": "56 C",
        "79215479": "55 T"
    },
    "pileup_79215399_tumor": "95 reads all T (no C among them; the four alt reads"
                             " with shared MD position 79215399 also show T there,"
                             " BQ 37-42, by direct seq indexing)",
    "md_tag_integrity": "MD mismatch letters disagree with the called bases at every"
                        " mismatch position (e.g. locus MD letter C vs observed A);"
                        " MD/NM here are not reliable, positions only. Weight pileup"
                        " calls and direct seq indexing instead.",
    "binomial_p_zero_alt_in_normal_given_tumor_vaf": 0.0035
}

with open(EV, "w") as f:
    json.dump(ev, f, indent=2)
print("evidence.json updated with derived_features")