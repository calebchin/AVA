import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0101/evidence.json"
d = json.load(open(p))
d["custom_features_VAR0101"] = {
    "derived_by": "VAR0101_extra.py / VAR0101_deep2.py (local copies; shared extractor unmodified)",
    "tumor_alt_reads_all_forward": 7,
    "tumor_alt_reads_reverse": 0,
    "normal_alt_read_strand": "forward",
    "tumor_alt_reads_extra_window_mismatches": "4 of 7 alt reads carry additional G>T@+6 / A>T@+7 (and +8/+9) mismatches at BQ 11-22, all forward strand; ref reads: window-MM median 0, 96% with zero",
    "tumor_forward_only_error_hotspot": "+6bp: 4 forward G>T; +7bp: 3 forward A>T (all 81 primary tumor reads in window)",
    "tumor_alt_end_dist_min_max": "5-21 bp (all 7 alt reads within 21bp of a read end; 1 within 5bp)",
    "tumor_alt_read_cigars": ["91M","50M3S","49M4S","53M","57M","56M","25M4D28M"],
    "tumor_alt_softclipped_3p": 2,
    "tumor_nearby_indel_on_alt_read": "one alt read has a 4bp deletion ~8bp upstream (25M4D28M, MQ40, NM7)",
    "context": "site sits in a low-complexity poly-CT/T tract (read tail 'TTTCTTTCTTTCTTTCTTTTTTTCT'); reads 50-57bp with soft-clips at the CT-rich 3' end",
    "alt_fragment_start_clusters": "241193803 / 844-847 / 867-869 (7 distinct but 3 tight clusters)",
    "no_overlapping_mate_evidence": "mates are >300bp away (tlen 400-615), so fragment-level cross-check not possible",
}
json.dump(d, open(p, "w"), indent=2)
print("merged; keys:", list(d.keys()))
