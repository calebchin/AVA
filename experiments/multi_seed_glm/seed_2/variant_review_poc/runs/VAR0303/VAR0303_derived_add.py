import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0303/evidence.json"
d = json.load(open(p))
d["derived_features"] = {
    "note": "Derived with modified extractor copy VAR0303_extractor.py and scratch view "
            "VAR0303_mismatch_map.py (pileup-modal base used as local reference; reads only).",
    "tumor_alt_bg_nm_excl_candidate": {"raw_nm": [1,1,2,1,2,2,5], "median": 2, "mean": 2.0,
        "min_extra_mismatches_outside_candidate": "5 of 7 alt reads carry >=1 additional mismatch "
        "beyond the candidate base; locus ref-read background NM mean=0.112 median=0 (n=170)"},
    "tumor_ref_nm": d.get("tumor_ref_nm"),
    "normal_ref_nm": d.get("normal_ref_nm"),
    "tumor_alt_mq_mean": 31.714, "tumor_ref_mq_mean": 57.359,
    "tumor_alt_mq_lt20": 2, "tumor_alt_mq0": 0,
    "tumor_alt_end_dist_within5": 2,
    "tumor_flanking_nonmodal_frac_range": [0.0, 0.0113],
    "normal_flanking_nonmodal_frac_range": [0.0, 0.0125],
    "mismatch_map": {
        "window_bp": 20,
        "local_ref_from_modal_pileup": "ATGAATCTCTTCTAAGCTCAGGACATTTGACACACACTTTG",
        "tumor_alt_reads": [["strand","mq","frag_start","mismatch_offsets_in_window"],
            ["-","39",149979039,[0]], ["-","45",149979043,[0]],
            ["+","27",149979056,[0,15]], ["-","8",149979082,[0]],
            ["-","40",149979082,[0]], ["-","3",149979142,[0]],
            ["+","60",149979171,[-3,0,14]]],
        "normal_alt_reads": [["-","8",149979082,[0]]],
        "coordination": "non-candidate mismatch offsets among alt reads are singletons "
            "(-3:1, +14:1, +15:1); no shared divergent-locus haplotype signature",
        "tumor_ref_window_mismatch_total": 11, "tumor_ref_n": 170,
        "normal_ref_window_mismatch_total": 14, "normal_ref_n": 79,
        "shared_fragment_start_tumor_and_normal_alt": 149979082
    }
}
json.dump(d, open(p, "w"), indent=2)
print("ok; top keys:", sorted(d.keys()))
