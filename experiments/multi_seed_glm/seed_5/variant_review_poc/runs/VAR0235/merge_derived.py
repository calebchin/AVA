import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0235/evidence.json"
d = json.load(open(p))
d["derived_features"] = {
    "note": "Features derived from custom scripts VAR0235_extra*.py run against bam_access (extractor run unmodified).",
    "germline_exclusion": {
        "normal_alt_reads": 0, "normal_depth": 80,
        "prob_zero_alt_in_normal_if_true_vaf_5.8pct": round(0.942**80, 6),
        "prob_zero_alt_in_normal_if_het_germline": None,
        "explanation": "If germline het (~50 pct VAF) expected ~40/80 alt reads in normal; 0/80 observed."
    },
    "alt_read_error_audit": {
        "alt_reads": 7,
        "nm_distribution": {"NM=1": 1, "NM=2": 6},
        "second_mismatch_explanation": "6 alt reads carry a second mismatch at chr12:11468414 (POS+100) where REF genome = A but both TUMOR (G:91/A:21) and NORMAL (G:31/A:27) pileups show the same mixed signal; it is sample-shared background, not an alt-read artifact (MD tags parsed: e.g. '36C99A12' => mismatches at POS and POS+100).",
        "alt_specific_mismatches": [
            {"read": "K00139:315:HKKFGBBXX:1:2107:1527:7030", "extra": "C>A at POS-14 with BQ=11 (low-quality sequencing error)"},
            {"read": "K00139:315:HKKFGBBXX:1:2210:5598:28812", "extra": "T>C at POS-40 with BQ=42"}
        ],
        "ref_read_background_nm": {"1": 19, "2": 1, "3": 1, "note": "19/113 ref reads carry a spurious mismatch, consistent with the shared POS+100 signal plus random errors"}
    },
    "alt_read_end_distances_minLR": [17, 19, 21, 23, 31, 36, 74],
    "alt_reads_within_5bp_of_end": 0,
    "instrument_error_check": {
        "expected_alt_reads_if_random_error": 121 * 4 * (10 ** (-4.2)) / 4,
        "expected": "~0.01 reads at BQ>=37 error rate",
        "observed": 7,
        "comment": "7 BQ>=37 reads cannot be random base errors."
    },
    "context_notes": [
        "One soft-clipped read (3S59M) at POS is REF (C, NM=0) and was correctly excluded from alt counts.",
        "Site POS+100 shows a mixed G/A signal in both samples (likely reference/haplotype quirk); it inflates NM on ~81 pct of all tumor reads equally and does not discriminate alt vs ref reads."
    ]
}
json.dump(d, open(p, "w"), indent=2)
print("ok")
