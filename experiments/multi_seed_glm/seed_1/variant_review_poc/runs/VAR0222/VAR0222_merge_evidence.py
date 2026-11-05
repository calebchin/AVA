#!/usr/bin/env python
"""Merge extractor output + all custom derived features into VAR0222/evidence.json."""
import json, os

D = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0222"
ev = json.load(open(os.path.join(D, "evidence.json")))
custom = json.load(open(os.path.join(D, "custom_features.json")))
ev["custom_features"] = {
    "note": "Derived by runs/VAR0222/VAR0222_extractor.py (modified copy; shared script untouched) "
            "plus targeted checks VAR0222_mate_check.py, VAR0222_cigar_check.py, VAR0222_lenbin.py, VAR0222_normal_bin.py.",
    "pseudo_ref_mismatch_context": custom["tumor"]["context"],
    "tumor_locus_strand_counts": custom["tumor"]["counts"],
    "strand_fisher_two_sided_p_recomputed": custom["tumor"]["strand_fisher_two_sided_p"],
    "p_all_4_alt_fwd_given_ref_53fwd_22rev": custom["tumor"]["p_all_alt_fwd_given_ref_fwd_frac"],
    "normal_locus_strand_counts": custom["normal"]["counts"],
}
ev["alt_read_quality_and_mates"] = {
    "note": ("Per alt read (5 reads incl. 1 duplicate, all strand '+'): read length, BQ at locus, "
             "full-read mean BQ, full-read mismatch count vs consensus pseudo-ref, local BQ window "
             "(locus-4..locus+4), and mate-pair info. Mates align 180-490bp from the locus and none "
             "covers it (no mate confirmation possible)."),
    "reads": [
        {"name": "K00139:315:HKKFGBBXX:3:2110:8622:48221", "strand": "+", "qlen": 58, "qpos": 31, "bq_locus": 22,
         "mapq": 60, "dup": False, "mean_bq_full": 37.8, "frac_bq_lt20": 0.034, "nm": 2,
         "bq_window_minus4_to_plus4": [42, 42, 42, 42, 22, 11, 11, 32, 42],
         "mate": {"start": 183068042, "covers_locus": False, "mapq": 60}},
        {"name": "K00139:315:HKKFGBBXX:1:1210:25309:22518", "strand": "+", "qlen": 59, "qpos": 27, "bq_locus": 22,
         "mapq": 60, "dup": True, "mean_bq_full": 37.1, "frac_bq_lt20": 0.034, "nm": 3,
         "bq_window_minus4_to_plus4": [42, 42, 42, 42, 22, 11, 11, 37, 37],
         "mate": {"start": 183068261, "covers_locus": False, "mapq": 60, "dup": True}},
        {"name": "K00139:315:HKKFGBBXX:7:2210:24751:25630", "strand": "+", "qlen": 56, "qpos": 26, "bq_locus": 22,
         "mapq": 60, "dup": False, "mean_bq_full": 37.9, "frac_bq_lt20": 0.054, "nm": 2,
         "bq_window_minus4_to_plus4": [42, 42, 42, 42, 22, 11, 11, 32, 37],
         "mate": {"start": 183068099, "covers_locus": False, "mapq": 60}},
        {"name": "K00139:315:HKKFGBBXX:5:2206:22173:23661", "strand": "+", "qlen": 54, "qpos": 19, "bq_locus": 11,
         "mapq": 60, "dup": False, "mean_bq_full": 29.7, "frac_bq_lt20": 0.185, "nm": 3,
         "bq_window_minus4_to_plus4": [42, 42, 42, 42, 11, 11, 22, 37, 42],
         "mate": {"start": 183068175, "covers_locus": False, "mapq": 60}},
        {"name": "K00139:315:HKKFGBBXX:7:1225:9170:34051", "strand": "+", "qlen": 53, "qpos": 16, "bq_locus": 11,
         "mapq": 42, "dup": False, "mean_bq_full": 30.4, "frac_bq_lt20": 0.208, "nm": 5,
         "bq_window_minus4_to_plus4": [42, 42, 42, 42, 11, 27, 27, 37, 42],
         "mate": {"start": 183068206, "covers_locus": False, "mapq": 60}},
    ],
    "alt_read_full_mismatch_offsets_vs_pseudoref": [
        "offset -6 T>A bq11", "offset 0 T>G bq11 x2", "offset 0 T>G bq22 x2", "offset 1 T>G bq11 x2",
        "offset 1 T>G bq27", "offset 5 T>G bq11", "offset 7 T>C bq11", "offset 14 T>G bq11", "offset 16 T>C bq11"],
}
ev["read_length_structured_evidence"] = {
    "tumor_qlen_distribution_at_locus": [[53, 3], [54, 1], [55, 2], [56, 2], [57, 1], [58, 3], [60, 2], [61, 1],
                                         [63, 1], [66, 1], [67, 1], [68, 1], [70, 1], [72, 1], [73, 1], [75, 2],
                                         [77, 1], [78, 1], [79, 1], [81, 1], [82, 1], [83, 3], [85, 1], [86, 1],
                                         [88, 1], [90, 1], [91, 1], [92, 1], [94, 1], [95, 2], [100, 1], [101, 2],
                                         [102, 1], [103, 2], [104, 2], [109, 1], [110, 1], [111, 2], [112, 2],
                                         [114, 1], [115, 1], [119, 2], [120, 1], [122, 1], [125, 1], [129, 1],
                                         [132, 1], [136, 1], [138, 2], [139, 2], [141, 1], [144, 1], [145, 1],
                                         [149, 3], [150, 3], [151, 1]],
    "tumor_alt_qlens": [53, 54, 56, 58, 59],
    "tumor_base_by_length_bin": {"le_60bp": {"G": 10, "T(alt)": 4}, "gt_60bp": {"G": 65, "T(alt)": 0}},
    "probability_all_4_alt_reads_in_le60_bin_if_allele_length_independent": 0.000665,
    "normal_base_by_length_bin": {"le_60bp": {"G": 10}, "gt_60bp": {"G": 53}},
    "normal_qlen_range": [53, 151],
    "normal_bq_by_length_bin": {"le_60bp": {"n": 10, "mean": 31.4, "min": 11, "max": 42},
                                "gt_60bp": {"n": 53, "mean": 39.9, "min": 11, "max": 42}},
    "all_alt_reads_same_rg": "WGS_IL_T_1", "hard_clip_bps": 0, "soft_clip_bps": 0,
}
with open(os.path.join(D, "evidence.json"), "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged evidence.json written, keys:", list(ev.keys()))