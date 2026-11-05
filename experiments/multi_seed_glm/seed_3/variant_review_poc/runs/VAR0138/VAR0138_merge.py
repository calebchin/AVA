import json

p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0138/evidence.json"
with open(p) as f:
    ev = json.load(f)

ev["agent_derived"] = {
    "note": "features derived via bam_access with local scripts VAR0138_extra*.py (copy-based, run in workdir)",
    "tumor_ref_read_NM_median": 0.0,
    "tumor_ref_read_NM_mean": 0.10,
    "tumor_alt_read_NM_median": 2.0,
    "alt_read_extra_nonconsensus_mismatch_counts": [0, 1, 1, 1, 1, 1, 1, 1, 1, 2],
    "alt_read_extra_mismatch_offsets_tally": {"+1": 9, "-8": 1},
    "linked_allele_1based_22253329": {
        "change_vs_consensus": "A>G",
        "tumor_counts": {"A": 89, "G": 9},
        "normal_counts": {"A": 55, "G": 0},
        "linked_with_CA_to_AG_haplotype": True,
        "g_reads_strands": {"F": 4, "R": 5},
        "g_reads_distinct_fragment_starts": 9,
    },
    "tumor_counts_1based_22253328": {"C": 89, "A": 10},
    "normal_counts_1based_22253328": {"C": 56, "A": 0},
    "tumor_counts_1based_22253330": {"C": 100},
    "alt_reads_with_C>": None if False else "10",
    "interpretation": "9/10 alt reads carry the second adjacent non-reference allele (A>G at 1-based 22253329) with BQ>=37; coherent linked haplotype CA>AG across 9 distinct fragments, both strands, tumor-only (0/56 in normal at both positions). One additional alt read (start 22253317) carries C>A alone at BQ 11 near the read end - consistent with a random error read.",
}

with open(p, "w") as f:
    json.dump(ev, f, indent=2)
print("evidence.json updated with agent_derived features")