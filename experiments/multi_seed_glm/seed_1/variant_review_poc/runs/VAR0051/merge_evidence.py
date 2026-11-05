import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0051/evidence.json"
d = json.load(open(p))
d["derived_features"] = {
    "method": "custom copy VA0051_extractor.py companion VAR0051_context.py using bam_access; CIGAR-walk pileup",
    "tumor_context_of_T_reads": {
        "consensus": "TTCTTCTTGTTAAATTTTCAG",
        "n_T": 84, "distinct_contexts": 14,
        "note": "context string = 10 bases upstream of locus through base after alt position"
    },
    "tumor_context_of_G_alt_reads": {
        "TTCTTCTTGTGAAATTTTCAG": 6,
        "TTCTTCTTGTG": 1,
        "n_G": 7, "distinct_contexts": 2,
        "note": "all 7 alt reads carry G in an otherwise reference-identical context; locus flanked by T-A/C, not a homopolymer"
    },
    "normal_context": "TTCTTCTTGTTAAATTTTCAG x49/61 T reads; zero G-supporting reads",
    "alt_reads_with_ref_mismatches_beyond_alt": "0 (all alt reads NM=1, i.e. only the variant itself)",
    "alt_reads_read_length_spread_of_end_dist": [0, 18, 28, 31, 37, 51, 70],
    "alt_reads_at_exact_read_end": 1,
    "tumor_alt_reads_bq_mapq_summary": "BQ=42 and MAPQ=60 for all 7 alt reads",
}
json.dump(d, open(p, "w"), indent=2)
print("merged")
