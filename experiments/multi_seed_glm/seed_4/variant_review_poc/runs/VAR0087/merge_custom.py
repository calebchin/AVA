import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0087/evidence.json"
d = json.load(open(p))
d["custom_features"] = {
    "tool_notes": "Derived by VAR0087_extractor.py / custom_analysis2.py / custom_analysis5.py (copies in workdir); extractor base output unchanged.",
    "tumor_ref_nm_median": 0.0,
    "tumor_ref_nm_mean": 0.42,
    "tumor_alt_nm_median": 5.0,
    "normal_ref_nm_median": 0.0,
    "normal_alt": [1],
    "alt_shared_mismatch_haplotype": [
        "pos 75808275: 3/3 alt reads G vs 54/54 ref reads A",
        "pos 75808286: 3/3 alt reads T vs 52/52 ref reads C",
        "pos 75808289: 3/3 alt reads C vs 51/53 ref reads T",
        "pos 75808306: 4/4 alt reads A vs 46/46 ref reads C",
        "pos 75808337 (candidate): 7/7 alt reads A vs 46/46 ref reads G"
    ],
    "tumor_alt_reads_forward_strand": 0,
    "tumor_ref_reads_forward_strand": 23,
    "normal_alt_read_mapq": 0,
    "normal_alt_read_shares_same_divergent_haplotype": True,
    "alt_read_mate_discordance": False,
    "alt_read_softclips_or_indels": 0
}
json.dump(d, open(p, "w"), indent=2)
print("merged")
