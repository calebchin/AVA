import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0179/evidence.json"
d = json.load(open(p))
d["derived_features"] = {
    "method": "Custom copy VAR0179_extractor.py: (a) direct fetch + exact cigar walk (softclip-aware) of every read overlapping chr8:2919712 in tumor and normal to verify alt-read set; (b) +/-40bp pileup with consensus-pseudo-reference to profile per-read mismatch burden; (c) per-base get_reference_positions for the two alt reads.",
    "verifications": {
        "alt_read_count_confirmed": 2,
        "third_candidate_read_resolved": "K00139:315:HKKFGBBXX:1:2210:2360:20848 (2S51M, reverse) carries C not T at 2919712 (BQ42) - confirmed REF, not an undetected alt",
        "normal_alt_by_direct_fetch": 0,
        "alt_read_1": {"name": "K00139:315:HKKFGBBXX:1:1126:18184:9052", "strand": "+", "bq": 27, "mapq": 60,
            "cigar": "55M", "softclip": 0, "nm": 3, "dist_from_start": 23, "dist_from_end": 31,
            "other_mismatches_within_40bp": 0, "mate_pos": 2920034},
        "alt_read_2": {"name": "K00139:315:HKKFGBBXX:1:2113:29684:34455", "strand": "+", "bq": 11, "mapq": 53,
            "cigar": "6S48M", "softclip": 6, "nm": 2, "dist_from_start": 36, "dist_from_end": 17,
            "note": "low-quality, T-rich noisy region (adjacent bases bq 11/11/22 at 2919708-2919709/2919707), mate_pos 2919855",
            "other_mismatches_within_40bp": "read is heavily discordant locally in its 3' portion"},
        "sequence_context": "T T C T T [C@pos] T T T C - alt C>T occurs at a C directly flanked by T bases (T-rich context) in both samples",
        "strand_context": "tumor ref reads 10 fwd / 24 rev; both alt reads fwd (2/0), Fisher p=0.1048"
    },
    "interpretation": {
        "supporting_reads": "1 plausible read (BQ27, MQ60, clean) + 1 implausible read (BQ11, 6bp softclip, MQ53, mismatch-rich)",
        "binomial_strand_bias_note": "expected fwd fraction among tumor reads 10/34=0.294; P(2/2 fwd | balanced)=0.294^2=0.086 (~3.5-fold LR against even sampling)"
    }
}
json.dump(d, open(p, "w"), indent=2)
print("evidence.json merged")
