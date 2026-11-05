import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0017/evidence.json"
d = json.load(open(p))
d["extra_features"] = {
    "method": "modified extractor copy VAR0017_extractor.py + extra_features.py/verify_context.py (alignment-aware via get_aligned_pairs/get_reference_sequence)",
    "tumor_ref_NM": {"mean": 0.55, "median": 0, "max": 5, "n_gt2": 4, "n": 31},
    "tumor_alt_reads": [
        {"start": 21192414, "cigar": "95M", "nm": 2, "mapq": 46, "alt_bq": 42, "end_dist": 8,
         "neighbor_mm": ["21192500 T>C bq32", "21192501 G>A bq42"]},
        {"start": 21192417, "cigar": "91M1I14M", "nm": 3, "mapq": 60, "alt_bq": 42, "end_dist": 22,
         "neighbor_mm": ["21192500 T>C bq42", "21192501 G>A bq42"]}
    ],
    "tumor_other_read": {"start": 21192480, "base": "T", "bq": 42, "mapq": 60, "nm": 0, "note": "single non-G non-A base, likely alignment-aware edge case; not G"},
    "normal_non_ref_reads": [
        {"start": 21192480, "base": "C", "bq": 11, "mapq": 52, "nm": 4,
         "neighbor_mm": ["21192494 C>G bq7", "21192500 C>A bq11"], "note": "low-BQ random base, not G"}
    ],
    "tumor_nonref_reads_naive": 1,
    "alt_haplotype_note": "both alt reads carry identical adjacent C>T at 21192500 alongside A>G; reads' full NM (2 and 3) is largely explained by this 2bp divergence + one 1bp insertion",
    "normal_alt_G_reads": 0,
    "tumor_alt_G_reads": 2,
    "alt_frag_starts": [21192414, 21192417]
}
json.dump(d, open(p, "w"), indent=2)
print("evidence.json updated,", len(d["extra_features"]), "extra feature keys")
