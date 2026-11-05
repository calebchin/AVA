import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0212/evidence.json"
d = json.load(open(p))
d["derived_features"] = {
    "method": "custom script (custom_check.py) over bam_access handles: +-15bp window pileup in both samples (primary, non-dup/supp/secondary reads), plus +/-10bp local read context and mate-pair fields of the 5 tumor alt reads",
    "tumor_window_local_muts_bp10": {
        "67381691_A_to_G": 1,
        "67381711_A_to_G_ALT": 5,
        "others": 0
    },
    "normal_window_local_muts_bp10": {
        "67381698_C": 1, "67381705_T": 1, "67381711_C": 1, "67381713_A": 1,
        "67381729_T": 1, "67381752_A": 1, "67381755_A": 1, "67381808_C": 1,
        "67381711_A_to_G_ALT": 0
    },
    "alt_reads_all_share_clean_local_context": "GTTGAGCACC[G]TTTCGTGAG (identical, unclipped, +/-' aligned)",
    "alt_reads_distinct_query_names": 5,
    "alt_reads_mates_all_on_chr6": True,
    "tumor_ref_depth_neighbors_median": 49,
    "no_indel_or_gap_nearby": True,
    "background_singleton_error_rate_normal": "~7 singleton errors across 65-70x window windows; a single base-specific recurrent error would likely have shown in 66 normal reads; observed 0"
}
json.dump(d, open(p, "w"), indent=2)
print("evidence.json updated")
