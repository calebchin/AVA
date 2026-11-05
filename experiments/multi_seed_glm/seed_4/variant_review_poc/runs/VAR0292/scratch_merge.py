import json, math
run_dir = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0292"
with open(run_dir + "/evidence.json") as fh:
    ev = json.load(fh)
with open(run_dir + "/derived_features.json") as fh:
    der = json.load(fh)
ev["derived_features"] = {
    "note": ("From modified extractor copy VAR0292_extractor.py: ref-read baselines, "
             "+/-20bp local-mismatch context (BQ>=30 majority consensus), alt-read "
             "5'-prime geometry, and MD-string analysis of the recurrent co-mismatch."),
    "tumor": der["tumor_extra"],
    "normal": der["normal_extra"],
    "co_mismatch_analysis": {
        "site_1based": 105771479,
        "md_letter": "C (reference base)",
        "carried_by": ("all 6 tumor alt reads and the single normal alt read; MD strings "
                       "e.g. tumor read NM=2 MD=8T46C28 -> mismatches at ref 105771432 (T->C, the "
                       "candidate) and 105771479 (C->T)"),
        "tumor_reads_at_479": {"total_covering": 72, "T_at_479": 18, "C_at_479": 54,
                               "T_at_479_carrying_candidate_C": 6,
                               "T_at_479_carrying_candidate_T": 0,
                               "candidate_C_reads_with_T_at_479": "6/6"},
        "normal_reads_at_479": {"total_covering": 92, "T_at_479": 15, "C_at_479": 77,
                                "T_at_479_carrying_candidate_C": 1,
                                "T_at_479_carrying_candidate_T": 0},
        "interpretation": ("The T-at-479 signal occurs at similar rate in BOTH samples "
                           "(18/72 tumor vs 15/92 normal, mixed strands, several MQ60 reads): a "
                           "shared/divergent-sequence signal, not a tumor-specific haplotype. "
                           "Zero reads covering 432 show 479-T without also showing 432-C in either "
                           "sample (0/23 tumor ref-haplotype covering-432 reads, 0/37 normal): the "
                           "candidate alt support is exactly the read population of the divergent "
                           "sequence, which enters the alignment with depressed MAPQ."),
        "alt_read_geometry": {"tumor_alt_5p_query_pos": [0, 6, 7, 8, 14, 17],
                              "tumor_qlen": [65, 74, 84, 93, 104, 104],
                              "normal_alt_5p_query_pos": [3],
                              "all_alt_reads_strand": "forward (all R1), 6/0 fwd/rev",
                              "all_alt_reads_are_R1": True},
        "stat_checks": {
            "5prime_edge_exclusivity": ("6/6 alt reads have qpos<=17; among tumor covering reads, "
                                        "34/53 ref reads (64%) have qpos>17 (start<=105771413); "
                                        "p ~ (34/59)^6 ~ 0.006 under uniform sampling"),
            "mapq_exclusivity": ("5/6 alt reads MAPQ<40 vs 0/53 ref reads MAPQ<40 "
                                 "(ref min 40; alt min 3)"),
            "nm_elevated": ("alt NM 2,2,2,2,3,4 vs ref NM histogram {0:43, 1:9, 3:1} tumor "
                            "and {0:32,1:31,2:1} normal"),
        },
    },
}
with open(run_dir + "/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged; keys:", list(ev.keys()))