import json
base = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0222/"
ev = json.load(open(base + "evidence.json"))
custom = {
  "note": "Features derived from custom scripts VAR0222_extractor.py (per-read seq/qual/CIGAR dump), VAR0222_indel_check.py and VAR0222_final_check.py (window consensus + neighbor-base counts). Position bases below are 1-based; read-position values are CIGAR-aware.",
  "alt_reads_total_at_824_any_bq": {"tumor": 5, "normal": 0},
  "alt_reads_primary_nondup": 4,
  "alt_read_bq_at_824": [22, 22, 22, 11, 11],
  "strand_of_alt_reads_incl_dup": "5/0 all forward",
  "read_lengths_of_alt_reads": [53, 54, 56, 58, 59],
  "ref_context_1based": "183067819-823 = TTTTT (homopolymer), 183067824-825 = GG, 183067826 = C, 183067827-828 = TT",
  "ref_read_base_at_825": "G in 72/72 tumor reads with BQ>=15 (1 low-BQ T)",
  "alt_reads_also_nonref_at_825": "4 of 5 alt reads call T at 183067825 (BQ 11,11,11,27) vs 0/75 ref reads -> GG->TT double-mismatch signature, not a single G>T",
  "alt_reads_also_nonref_at_826_831": "1 alt read (NM=5, MQ 42) carries extra downstream mismatches at 183067829-831 (TTTTTT vs ref TTTGT...)",
  "quality_colapse_pattern": "identical BQ dip (22,11,11) spanning 824-826 in 3 of 5 alt reads; T-homopolymer overrun into GG",
  "mq_note": "alt MQ fine (median 60, one 42, no MQ0) and 4-5 distinct fragment starts; these features do NOT rescue the double-mismatch signature",
  "normal_at_824": "G in 63/63 reads, zero T (alt absent in normal, depth 63)",
  "neighbor_consensus_tumor_bq15": {"183067820": "T", "183067821": "T", "183067822": "T", "183067823": "T", "183067824": "G(74)+T(2 low-bq excluded)", "183067825": "G(72)+T(1)", "183067826": "C", "183067827": "T", "183067828": "T"},
  "deep_per_read_dump": "see deep_evidence.json in this directory"
}
ev["custom_features"] = custom
json.dump(ev, open(base + "evidence.json", "w"), indent=2)
print("evidence.json updated with custom_features; keys:", sorted(ev.keys()))
