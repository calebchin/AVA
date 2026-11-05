import json
base = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0329/"
ev = json.load(open(base + "evidence.json"))
win = json.load(open(base + "window_check.json"))
ev["derived_extra"] = {
    "method": "custom script VAR0329_window.py using bam_access open_tumor/open_normal; pysam pileup stepper=nofilter over chr3:116128819-116128939",
    "tumor_min_depth_in_window": 5,
    "tumor_other_minor_allele_positions_pct_ge15": win["tumor_imbalanced"],
    "normal_other_minor_allele_positions_pct_ge15": win["normal_imbalanced"],
    "tumor_pos_of_interest_counts": {"G": 44, "ref_A": 0},
    "normal_pos_of_interest_counts_from_pileup": win["window_pileup"]["normal"].get("116128879"),
    "interpretation": "Tumor pileup at chr3:116128879 is 44/44 G (VAF 1.0); across +/-60bp there are no other positions with a minor allele >=15% in either sample and no indel/refskip clusters, i.e. no local misalignment or nearby-mismatch signature.",
}
json.dump(ev, open(base + "evidence.json", "w"), indent=2)
print("merged")
