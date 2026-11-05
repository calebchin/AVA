"""Merge derived (custom) features into evidence.json."""
import json

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0141/evidence.json"
with open(path) as f:
    ev = json.load(f)

derived = {
    "source": "custom scripts custom_view.py / mate_check.py / end_test.py in VAR0141 workdir (shared extractor copied unmodified to VAR0141_extractor.py; shared scripts untouched)",
    "window": "chr16:1268443-1268523 (custom +/-40bp views, 400bp window for mate lookup)",
    "tumor_base_composition_at_site": {"F_G": 19, "R_G": 38, "R_A": 3},
    "normal_base_composition_at_site": {"F_G": 12, "R_G": 23},
    "ref_context_1268478_1268488": "AGAGCGAGACT (site is G of CpG 1268482-1268483; GA/purine-rich local sequence)",
    "tumor_alt_reads_detail": [
        {"qname": "K00139:315:HKKFGBBXX:5:1223:28394:36582", "strand": "R", "pair": "R2", "cigar": "75M",
         "mq": 60, "bq": 42, "nm": 1, "enddist_left": 69, "enddist_right": 5, "frag_start": 1268414,
         "mate_covers_site": False, "mate_span": "1268349-1268475", "other_mismatches_in_40bp_window": 0},
        {"qname": "K00139:315:HKKFGBBXX:7:1207:16387:43386", "strand": "R", "pair": "R2", "cigar": "58M",
         "mq": 56, "bq": 32, "nm": 1, "enddist_left": 56, "enddist_right": 1, "frag_start": 1268427,
         "mate_covers_site": False, "mate_span": "1268314-1268371", "other_mismatches_in_40bp_window": 0},
        {"qname": "K00139:315:HKKFGBBXX:5:1106:1690:26017", "strand": "R", "pair": "R2", "cigar": "62M2D7M",
         "mq": 40, "bq": 37, "nm": 3, "enddist_left": 49, "enddist_right": 21, "frag_start": 1268434,
         "mate_covers_site": False, "mate_span": "1268389-1268446",
         "other_mismatches_in_40bp_window": 0, "note": "adjacent 2bp deletion at 1268496-7 near read end; MQ40"},
    ],
    "tumor_alt_frac_all_R2": 1.0,
    "tumor_alt_frag_starts_span_bp": 21,
    "mate_agreement_tumor": {"fragments_with_both_mates_covering_site": 2, "both_ref_G_G": 2, "discordant": 0,
                             "note": "no alt read has a mate covering the site; each alt is a single per-fragment observation"},
    "end_distance_stratification_tumor": {"A_within_10bp_of_read_end": "2/14", "A_beyond_10bp": "1/46",
                                          "G_within_10bp": "12/14", "G_beyond_10bp": "45/46"},
    "end_distance_stratification_normal": {"A_within_10bp_of_read_end": "0/11", "A_beyond_10bp": "0/24"},
    "window_background_mismatch_pattern": "isolated 1-read disagreements scattered at ~13 other positions in +/-40bp window in tumor (typical noise floor); no other site shows strand-homogeneous end-clustered support",
}
ev["derived"] = derived
with open(path, "w") as f:
    json.dump(ev, f, indent=2)
print("evidence.json updated with derived features")