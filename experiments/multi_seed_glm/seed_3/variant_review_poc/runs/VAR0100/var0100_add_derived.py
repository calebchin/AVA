import json
p = "evidence.json"
d = json.load(open(p))
d["derived_features"] = {
    "note": "custom features added by VAR0100 subagent probe (var0100_probe.py / var0100_mate_probe.py / var0100_normal_probe.py); only extractor-supported fields below",
    "tumor_alt_read_end_positions_always_same": {
        "rend_query_alignment_end": 4764299,
        "last_aligned_ref_base": 4764298,
        "variant_pos_1based": 4764292,
        "offset_from_last_base_bp": 7,
        "n_of_4_alt_reads_at_this_single_end_coord": 4,
        "n_forward_ref_reads_ending_same_coord": 2,
        "g_frac_within_this_end_cohort": 0.667,
        "overall_tumor_vaf": 0.0645,
        "hypergeometric_p_4of4_alt_in_this_cohort": 0.00042,
        "reverse_reads_at_site_total": 30,
        "reverse_reads_supporting_alt": 0
    },
    "tumor_alt_reads_mate_span_locus": False,
    "tumor_alt_mate_starts": [4764510, 4764519, 4764569, 4764639],
    "alt_read_terminal_seqs_ref_forward_orientation": ["GGCCGAGQCQ".replace("QCQ","GCAGG")]*4,
    "ref_terminal_seq_for_reads_with_same_end": "GGCCAAGGCAGG",
    "normal_forward_reads_ending_same_coord_4764299": 2,
    "normal_reads_showing_alt_among_that_cohort": 0,
    "normal_base_breakdown": "A:70/70",
    "alt_base_quality_by_read": [42, 42, 27, 7]
}
json.dump(d, open(p, "w"), indent=2)
print("derived features appended")
