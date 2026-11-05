#!/usr/bin/env python
"""Append VAR0097 custom-derived features to evidence.json (run-dir only)."""
import json

P = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0097/evidence.json"
d = json.load(open(P))

# Derived from my modified extractor copy (VAR0097_extractor.py) and the
# context probe (VAR0097_context_check.py). 0-based->1-based note: aligned-pair
# reference position rp corresponds to rp+1 in 1-based coords; rp=21636436 IS
# the candidate site (21636437 1-based), so it is not an independent mismatch.
d["custom_checks"] = {
    "derived_by": "VAR0097_extractor.py (modified copy) + VAR0097_context_check.py",
    "extractor_changes": (
        "Copied shared extractor into run dir; added per-read qpos/readlen/start_off "
        "capture, REF-read baseline distributions (end_dist, NM, softclip, "
        "fragment-start-offset, query-offset-along-read), NM/offset histograms, and "
        "an 'extended' block; added absolute sys.path for bam_access (script moved "
        "out of scripts dir). Shared script untouched."),
    "tumor": {
        "ref_readend_baseline": {"n": 105, "median_end_dist": 24.0, "mean_end_dist": 25.981,
                                 "frac_within_5bp": 0.152, "frac_within_30bp": 0.581},
        "ref_qpos_le21_frac": 0.229, "ref_qpos_le10_frac": 0.162,
        "alt_qpos_le21_frac": 1.0, "alt_qpos_le10_frac": 0.625,
        "alt_query_frac": [0.01, 0.04, 0.06, 0.08, 0.08, 0.10, 0.14, 0.17],
        "ref_NM0_of_105": 102, "ref_NM_ge1_of_105": 3, "alt_NM_min": 2,
        "ref_softclipped_of_105": 0, "alt_softclipped_of_8": 2,
        "alt_extra_mismatches_within_15bp_of_site": [
            {"read": "3:1207:27542:12919", "pos_0based": 21636424, "base": "G", "same_pos_also_in_normal_alt_read": True},
            {"read": "1:2101:8927:25190", "pos_0based": 21636424, "base": "G", "same_pos_also_in_normal_alt_read": True},
        ],
        "read_median_len": 119,
        "binom_note": "8/8 alt reads have variant qpos<=21bp vs 22.9% ref baseline: P(binomial)~1.5e-5",
    },
    "normal": {
        "ref_qpos_le25_frac": 0.345, "alt_qpos_le25_frac": 1.0,
        "alt_read_identity": "5:1210:23035:47728",
        "alt_read_profile": "fwd, MQ=33 (ref median 60), NM=4 (ref 54/58 NM=0), softclip=5 (ref 0/58), "
                            "carries same flanking G mismatch at pos 21636425 as 2 tumor alt reads",
        "ref_NM0_of_58": 54, "ref_softclipped_of_58": 0,
    },
}

json.dump(d, open(P, "w"), indent=2)
print("evidence.json updated:", sorted(d.keys()))