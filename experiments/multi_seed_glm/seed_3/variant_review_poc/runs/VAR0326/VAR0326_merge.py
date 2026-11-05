import json

ev = json.load(open("evidence.json"))
ev["derived_features"] = {
    "alt_read_id": "K00139:315:HKKFGBBXX:1:1108:29623:35862",
    "alt_read_cigar": "117M",
    "alt_read_nm": 2,
    "alt_read_nm_composition": "variant base chr7:115563236 T + one extra mismatch, T at immediately adjacent chr7:115563237 (BQ 42)",
    "adjacent_base_115563237_consensus": "C",
    "tumor_reads_with_T_at_115563236": "1/172",
    "tumor_reads_with_T_at_115563237": "1/173 (the same single read)",
    "normal_reads_with_T_at_115563236": "0/68",
    "normal_reads_with_T_at_115563237": "0/72",
    "alt_read_strand": "+",
    "alt_read_fragment_start": 115563168,
    "alt_read_template_length": 407,
    "alt_read_mate_start": 115563438,
    "consensus_check": "every base -60..+60 around the locus is monomorphic in tumor pileup except the single alt read (consensus identical with and without duplicate-flagged reads)",
    "tumor_dup_flagged_reads_+/-60bp_window": 11,
    "tumor_per_read_nonvar_mismatch_histogram": {"0": 334, "1": 24, "2": 5, "3": 2},
    "normal_per_read_nonvar_mismatch_histogram": {"0": 146, "1": 10, "2": 3, "3": 2},
    "other_reads_mismatches_vs_consensus_max": 3
}
json.dump(ev, open("evidence.json", "w"), indent=2)
print("evidence.json updated with", len(ev["derived_features"]), "derived features")
