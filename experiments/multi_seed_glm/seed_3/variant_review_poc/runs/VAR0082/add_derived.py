import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0082/evidence.json"
with open(p) as f:
    ev = json.load(f)
ev["derived_features"] = {
    "method": "custom pysam pileups (extra_context.py, mm_context.py, window_pileup.py) via bam_access; derived from extractor copy",
    "tumor_alt_strand": "all 5 alt reads forward; alt on 0 of 17 reverse-strand reads at this pos",
    "tumor_forward_ref_vs_alt": "5 alt of 13 forward-strand reads (0.38) vs 0 alt of 17-18 reverse (0 of 18)",
    "tumor_other_baseq7_alts": 2,
    "tumor_alt_softclipped_at_1d_junction": 2,
    "germline_1bp_deletion_nearby": "1bp deletion ~chr9:32260540 shared by tumor and normal (1D cigars in both); soft-clipped reads at junction in tumor",
    "tumor_forward_only_lowVAF_mismatch_scatter_530_591": {
        "pos547_T": 1, "pos552_C": 1, "pos561_A": 1, "pos564_G": 1, "pos565_C": 3,
        "pos569_C": 2, "pos572_C": 1, "pos575_C": 1, "pos576_T": 1, "pos577_T": 1,
        "pos582_T": 1, "pos583_C": 1, "pos585_T": 1, "pos591_T": 1, "pos558_C( THIS )": 5,
    },
    "normal_forward_plus_reverse_errors_in_same_window": {"pos565_G": 1, "pos558_G_bq7": 1},
    "tumor_fwd_baseq_median_530_591_vs_rev": "fwd medians drop to 11-37 across 546-594 while rev stays 37-42",
    "alt_reads_downstream_extra_mismatches": "both junction alt reads (start 32260541, 4S57M & 9S46M) carry extra mismatches beyond the locus (565T/569A/572A and 577A/582T) - shifted-alignment signature",
}
with open(p, "w") as f:
    json.dump(ev, f, indent=2)
print("appended derived_features")
