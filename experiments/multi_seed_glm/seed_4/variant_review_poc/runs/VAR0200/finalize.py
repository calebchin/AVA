import json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0200")

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0200/evidence.json"
ev = json.load(open(path))

ev["custom_features"] = {
    "method": "custom_view.py + scan2.py (modified/derived analyses run from working-dir copies; extractor untouched)",
    "tumor_alt_read_per_read": [
        {"name": "1:2118:6339:4006", "flag": 99, "mapq": 40, "bq": 42, "nm": 1,
         "md": "93T37", "pos_in_read": "93/131", "lane_tile": "1:2118",
         "verdict": "clean: single mismatch = variant only, mid-read, high MQ"},
        {"name": "5:2226:11495:49047", "flag": 99, "mapq": 3, "bq": 42, "nm": 1,
         "md": "68T12", "pos_in_read": "68/81", "lane_tile": "5:2226",
         "verdict": "compromised: mapping_quality 3 (poorly placed read)"},
        {"name": "7:1111:10500:29568", "flag": 99, "mapq": 40, "bq": 37, "nm": 1,
         "md": "68T34", "pos_in_read": "68/103", "lane_tile": "7:1111",
         "verdict": "clean: single mismatch = variant only, mid-read, high MQ"},
        {"name": "3:2224:22568:47517", "flag": 163, "mapq": 40, "bq": 37, "nm": 4,
         "md": "23A8A11T3A4", "pos_in_read": "44/53", "lane_tile": "3:2224",
         "verdict": "compromised: NM=4 with 3 additional mismatches, 9bp from 3' end, local consensus diverges",
         "note": "context tcccgttttacagga[C]gtgcagac vs consensus tccagttttacagga[C]gtgaagactgag"},
    ],
    "tumor_alt_distinct_fragments": 4,
    "tumor_alt_distinct_lanes_tiles": 4,
    "tumor_alt_read1_read2": {"read1_flag99": 3, "read2_flag163": 1},
    "tumor_fwd_reads_at_locus": 9, "tumor_rev_reads_at_locus": 15,
    "tumor_alt_fwd_frac": 4/9, "tumor_alt_rev_frac": 0/15,
    "local_context": "tccagttttacagga[T>C]gtgaagactgag  (no homopolymer at variant)",
    "window_scan_300bp_tumor": "only strand-skewed multi-read minority site = the variant; other error sites 1-2 reads on both strands (A>C, A>G)",
    "window_scan_2000bp_tumor_T>C_sites": ["159047270 1f/1r", "159050284 0f/2r (far cluster)"],
    "window_scan_normal_300bp": "no T>C minority site within +/-300; 0/34 alt at locus (14 fwd, 20 rev all ref)",
    "nearby_strand_skewed_error_precedent": "normal 159049152 G>A fwd=6/15 rev=0/22 (artifact-class pile ~250bp away)",
    "far_cluster_159050284_346": "dense minority mismatches present in BOTH tumor and normal -> shared misalignment region, does not overlap locus",
}

json.dump(ev, open(path, "w"), indent=2)
print("evidence.json updated, keys:", list(ev.keys()))