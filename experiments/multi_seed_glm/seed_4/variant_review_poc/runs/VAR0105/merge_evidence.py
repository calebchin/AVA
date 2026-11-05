import json

base = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0105"
ev = json.load(open(base + "/evidence.json"))
ext = json.load(open(base + "/ext_features.json"))

# compact derived-feature summary (full aux views kept in ext_features.json)
ev["extended_features"] = {
    "note": ("Derived with local scripts (extract_ext*.py, extract_realign.py) in the run dir, "
             "using the shared bam_access helper and a consensus built from tumor+normal reads; "
             "no external files, no labels."),
    "local_sequence_context_consensus_15bp_around_locus": (
        "CCCTCTATGTG [A A A A A A A] TGCA TATATATATATATA AAAAAAAAA TGAGG -- "
        "locus = first A of a 7bp poly-A run immediately followed by an (AT)n dinucleotide repeat"),
    "tumor_alts": [
        {"name": "K00139:315:HKKFGBBXX:1:1223:15666:34719", "read_len": 60, "qpos": 31,
         "strand": "+", "is_read2": True, "locus_bq": 32, "mapq": 60, "nm": 4,
         "first_divergence_vs_consensus": "locus (0)",
         "post_locus_mismatches": [[2, "G", "A", 11], [16, "C", "A", 11], [18, "G", "A", 11]],
         "mate": {"strand": "-", "mapq": 60, "nm": 0, "len": 128, "start": 65909242, "mate_min_bq": 37}},
        {"name": "K00139:315:HKKFGBBXX:3:2219:23644:44212", "read_len": 54, "qpos": 22,
         "strand": "+", "is_read2": True, "locus_bq": 22, "mapq": 40, "nm": 7,
         "first_divergence_vs_consensus": "locus (0)",
         "post_locus_mismatches": [[2, "G", "A", 11], [6, "T", "A", 22], [10, "T", "A", 22],
                                   [12, "T", "A", 11], [14, "C", "A", 11], [22, "C", "A", 11]],
         "mate": {"strand": "-", "mapq": 60, "nm": 0, "len": 94, "start": 65909382, "mate_min_bq": 37}},
        {"name": "K00139:315:HKKFGBBXX:3:1122:9556:10880", "read_len": 56, "qpos": 20,
         "strand": "+", "is_read2": True, "locus_bq": 11, "mapq": 60, "nm": 3,
         "first_divergence_vs_consensus": "locus (0)",
         "post_locus_mismatches": [[4, "G", "A", 11], [7, "G", "T", 11]],
         "mate": {"strand": "-", "mapq": 60, "nm": 0, "len": 75, "start": 65909345, "mate_min_bq": 32}},
    ],
    "before_locus_mismatches_all_alt_reads": 0,
    "tumor_ref_nm_distribution": {"0": 20, "1": 6, "2": 1},
    "tumor_ref_reads_with_nm_ge3": 0,
    "normal_ref_nm_distribution": {"0": 42, "1": 7, "2": 2, "3": 2},
    "normal_t_at_locus": 0, "normal_locus_min_bq": 22,
    "reads_with_post_locus_mismatch_junk": {"tumor_alt_reads": "3/3 (100%)", "tumor_ref_reads": "2/27 (7.4%)"},
    "coupling_p_junktail_reads_all3_are_the_3_T_supports": round((3/30)*(2/29)*(1/28), 6),
    "regional_background_pm100bp": {
        "positions_with_ge2_minorsig_support_tumor": [
            {"offset": 0, "ref": "A", "minor": "T", "n": 3, "bqs": [11, 22, 32]},
            {"offset": 2, "ref": "A", "minor": "G", "n": 3, "bqs": [11, 11, 27]}],
        "positions_with_ge2_minorsig_support_normal": [{"offset": -6, "ref": "T", "minor": "A", "n": 2}],
        "note": "counts over ~160 covered positions (>=15x); G-at-+2 signal shares 2 of its 3 reads with the locus T signal"},
    "locus_bq_stratified_T_calls": {"bq_ge30_reads": "1 of 26 calls T", "bq_lt30_reads": "2 of 4 call T"},
    "gap_allowRealignment_test": ("Needleman-Wunsch re-alignment of each alt read against the 300bp local "
                                  "consensus with affine gaps (open -5, ext -1) returned the SAME mismatch "
                                  "sets as BWA (mism=4/7/3, no internal gaps): the T is genuinely in the "
                                  "read sequence, not a BWA mis-placement of an intact A-run."),
}

json.dump(ev, open(base + "/evidence.json", "w"), indent=2)
print("evidence.json merged; top-level keys:", list(ev.keys()))
