import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0273/evidence.json"
d = json.load(open(p))
d["derived_features"] = {
    "window_bp": 40,
    "tumor_alt_reads_extra_HQ_mismatches_excl_site": {"n": 11, "with_extra": 0, "max_extra": 0,
        "note": "0 of 11 alt reads carry any additional base deviating from the local-40bp-pileup-consensus outside the variant position (BQ>=30); no misalignment signature in the flanks"},
    "tumor_ref_reads_extra_HQ_mismatches_excl_site": {"n": 98, "with_extra": 0, "max_extra": 0},
    "normal_window_check": "73/73 reads G at site; no alt and no local-consensus deviations in the +/-40bp window", 
    "end_dist_background": {
        "ref_reads_at_site": {"n": 99, "median_end_dist": 20, "frac_within_5bp": 0.101, "frac_within_30bp": 0.646, "typical_read_len": [56,118,150,151,144]},
        "alt_reads_at_site": {"n": 11, "median_end_dist": 12, "frac_within_5bp": 0.273, "frac_within_30bp": 0.818},
        "note": "alt reads are only modestly more end-proximal than the ref-read background at this site"
    },
    "scripts_used": ["extract_pileup_features.py (shared, run as-is)", "VAR0273_window_check.py (my copy)", "VAR0273_mismatch_context.py (my copy)", "VAR0273_mismatch_excl_site.py (my copy)", "VAR0273_enddist_bg.py (my copy)"]
}
json.dump(d, open(p, "w"), indent=2)
print("evidence.json updated with derived_features")
