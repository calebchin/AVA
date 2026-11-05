import json
p = "evidence.json"
ev = json.load(open(p))
ev["custom_features"] = {
    "modified_extractor_note": ("Copies VAR0215_context.py and VAR0215_orient.py (in workdir) were "
        "derived from scripts/extract_pileup_features.py to add: +/-100bp neighborhood per-position "
        "mismatch profile split by read strand (raw read-space, pysam query_sequence), per-alt-read "
        "detail (mate position, read-length position, in-read sequence context), window-strand "
        "mismatch-type tally, neighbor-window normal mismatch rate, and a raw-base-vs-strand "
        "orientation check. Main evidence.json below is the unmodified shared-extractor output."),
    "bam_orientation_convention": ("Raw (query_sequence) bases on BOTH strands match reference "
        "orientation at this locus (normal: 13 fwd T / 11 rev T); dataset stores reverse reads "
        "reference-oriented, so read raw base C == forward alternate C. is_reverse flag is the "
        "physical fragment/sequencing orientation and remains interpretable."),
    "neighborhood_mismatch_profile": {
        "window_bp": "+/-100",
        "positions_with_any_mismatch": 24,
        "max_nonconsensus_reads_at_any_other_position": 2,
        "candidate_position_nonconsensus_reads": 7,
        "window_nonconsensus_f_slots": 15, "window_nonconsensus_r_slots": 17,
        "window_base_slots_per_strand": 1559,
        "interpretation": ("Background per-base error ~1.0-1.5% spread thinly (1-2 reads/position); "
            "the candidate's 7 same-strand reads at one position is a ~7-14x excess with no "
            "neighboring strand-restricted error cluster (no damage-context signature).")},
    "alt_read_strand_detail": {
        "alt_fwd": 0, "alt_rev": 7,
        "ref_fwd": 38, "ref_rev": 30,
        "fisher_strand_p": 0.00519,
        "expected_fwd_alts_if_real_at_0.44_fwd_rate": round(7*38/68, 1),
        "p_zero_fwd_given_7_binomial_0.44": 0.0171,
        "alt_qpos_from_read_end": [62, 37, 11, 25, 23, 21, 0],
        "alt_mate_starts": [35200945, 35200916, 35200713, 35200898, 35200781, 35200702, 35200754],
        "alt_read_inread_context": "CCTT/C/TTCA shared by all 7 (raw read-space)"},
    "normal_window_mismatch_positions": 7,
    "normal_window_max_nonconsensus_per_position": 2
}
json.dump(ev, open(p, "w"), indent=2)
print("evidence.json updated with custom_features")
