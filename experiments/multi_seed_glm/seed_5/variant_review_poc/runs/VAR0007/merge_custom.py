import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0007/evidence.json"
d = json.load(open(p))
d["custom_checks"] = {
    "probe": "VAR0007_probe.py (my copy, reads bam_access tumor/normal directly)",
    "tumor_alt_read_details": [
        {"qname": "K00139:315:HKKFGBBXX:1:1101:17879:29410", "flag": 147, "rev": True,
         "aln_start": 23686765, "aln_end": 23686870, "read_len": 106, "cigar": "106M",
         "NM": 1, "mapq": 60, "alt_base_is_last_sequenced_base": True,
         "mate_start_1based": 23686486, "tlen": -385},
        {"qname": "K00139:315:HKKFGBBXX:3:1208:4846:6450", "flag": 147, "rev": True,
         "aln_start": 23686765, "aln_end": 23686851, "read_len": 87, "cigar": "87M",
         "NM": 1, "mapq": 60, "alt_base_is_last_sequenced_base": True,
         "mate_start_1based": 23686433, "tlen": -419},
    ],
    "alt_reads_distinct_fragments": 2,
    "alt_reads_all_terminal_base": True,
    "alt_reads_all_reverse_read2": True,
    "normal_alt_reads": 0,
    "normal_depth": 78,
}
json.dump(d, open(p, "w"), indent=2)
print("evidence.json updated with custom_checks")
