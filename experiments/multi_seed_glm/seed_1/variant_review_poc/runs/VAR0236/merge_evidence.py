import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0236/evidence.json"
with open(p) as f:
    ev = json.load(f)
ev["custom_views"] = {
    "method": "modified copy VAR0236_extractor.py + alt_read_detail.py + custom_checks.py "
              "(added: read-name/fragment identity, mate fetch, reference reconstruction "
              "from normal MQ60 reads, terminal-base position analysis). No label sources used.",
    "alt_read_identities": [
        {"qname": "K00139:315:HKKFGBBXX:3:1214:32160:33471", "lane_tile": "3:1214", "rev": True,
         "ref_start": 164755095, "ref_end": 164755150, "mate_start": 164754648,
         "mate_overlaps_site": False, "mate_nm": 0, "site_is_terminal_read_base": True,
         "alt_bq": 32, "alt_bq_in_read_context": [32,42,42,42,42,42,42]},
        {"qname": "K00139:315:HKKFGBBXX:3:1224:16915:26966", "lane_tile": "3:1224", "rev": True,
         "ref_start": 164755095, "ref_end": 164755212, "mate_start": 164754744,
         "mate_overlaps_site": False, "mate_nm": 0, "site_is_terminal_read_base": True,
         "alt_bq": 37, "alt_bq_in_read_context": [37,42,42,42,42,42,42]},
        {"qname": "K00139:315:HKKFGBBXX:5:1228:21675:28355", "lane_tile": "5:1228", "rev": True,
         "ref_start": 164755095, "ref_end": 164755227, "mate_start": 164754775,
         "mate_overlaps_site": False, "mate_nm": 0, "site_is_terminal_read_base": True,
         "alt_bq": 37, "alt_bq_in_read_context": [37,42,42,42,42,42,42]}
    ],
    "alt_reads_distinct_molecules": 3,
    "alt_reads_all_reverse": True,
    "alt_reads_all_same_ref_start": 164755095,
    "ref_reads_ref_start_range": [164754963, 164755095],
    "mismatches_vs_consensus_ref_per_alt_read": [1, 1, 1],
    "sole_mismatch_is_the_alt_base_in_every_alt_read": True,
    "mates_of_alt_reads_nm": [0, 0, 0],
    "reference_context_pos_minus10_to_plus10": "TTGCTTTCACCAAAATATGGT",
    "ref_base_confirmed_C": True
}
with open(p, "w") as f:
    json.dump(ev, f, indent=2)
print("merged evidence.json written; custom_views keys:", list(ev["custom_views"].keys()))
