#!/usr/bin/env python
"""Merge custom derived features (probe.py / probe2.py results) into evidence.json."""
import json

WD = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0288"
with open(f"{WD}/evidence.json") as fh:
    ev = json.load(fh)

derived = {
    "custom_probe": "probe.py (fixed pysam get_aligned_pairs coordinate order) + probe2.py adjacent-window scan",
    "alt_read_full_context": [
        {"name": "K00139:315:HKKFGBBXX:1:2118:18265:4621", "strand": "+", "read_len": 63, "cigar": "63M",
         "qpos": 61, "dist_to_3p_end": 1, "bq": 32, "mapq": 60, "nm": 1, "start": 7329110},
        {"name": "K00139:315:HKKFGBBXX:5:1122:11454:21692", "strand": "+", "read_len": 62, "cigar": "62M",
         "qpos": 60, "dist_to_3p_end": 1, "bq": 32, "mapq": 60, "nm": 1, "start": 7329111},
        {"name": "K00139:315:HKKFGBBXX:5:1227:25867:20250", "strand": "+", "read_len": 112, "cigar": "112M",
         "qpos": 17, "dist_to_5p_end": 17, "bq": 11, "mapq": 60, "nm": 4, "start": 7329154,
         "extra_minor_T_positions": [7329174, 7329175, 7329177]},
        {"name": "K00139:315:HKKFGBBXX:7:2227:19838:25806", "strand": "+", "read_len": 53, "cigar": "53M",
         "qpos": 16, "dist_to_5p_end": 16, "bq": 42, "mapq": 40, "nm": 6, "start": 7329155,
         "extra_minor_T_positions": [7329174, 7329175, 7329177]},
    ],
    "adjacent_window_minor_T_reads": {
        "pos_7329174": {"major": "A:71", "minor": "T:2", "minor_reads": ["...25867:20250", "...19838:25806"]},
        "pos_7329175": {"major": "C:72", "minor": "T:2", "minor_reads": ["...20250", "...25806"]},
        "pos_7329177": {"major": "G:71", "minor": "T:2", "minor_reads": ["...20250", "...25806"]},
        "same_reads_as_variant_support": True,
        "normal_adjacent_minor_reads": 0,
    },
    "local_consensus_context": {"7329171": "T", "7329172": "C(variant)", "7329173": "T"},
    "tumor_nm_distribution_all_reads_spanning_site": {"0": 70, "1": 5, "4": 1, "6": 1},
    "notes": [
        "2/4 alt reads carry the T as the FINAL aligned base of short 62-63bp reads.",
        "2/4 alt reads are multi-mismatch reads (NM=4 and NM=6) that ALSO carry minor T at three adjacent positions (7329174/75/77), i.e. their mismatches cluster across ~5bp; this accounts for their full NM.",
        "All 4 alt reads forward-strand; 4/4 within 30bp of a read end; one alt BQ=11.",
    ],
}
ev["derived_features"] = derived

with open(f"{WD}/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print("evidence.json updated with derived_features")