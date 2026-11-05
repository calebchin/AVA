import json
base = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0045/evidence.json"))
custom = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0045/custom_view.json"))
custom = {k: v for k, v in custom.items() if k not in ("variant_id", "locus")}
derived = {
  "alt_reads_distinct_qnames_molecules": 5,
  "alt_read_lengths": {"n": 5, "min": 54, "max": 59},
  "ref_read_length_all": {"n": 95, "median": 79, "range": [53, 146]},
  "alt_reads_within_10bp_var_mismatch_mean": 2.2,
  "ref_reads_within_10bp_var_mismatch_mean": 0.067,
  "ref_reads_short_le63bp_count": 30,
  "ref_reads_short_le63bp_mismatch_mean": 0.2,
  "ref_reads_long_gt63bp_count": 60,
  "ref_reads_long_gt63bp_mismatch_mean": 0.0,
  "alt_reads_with_extra_nonvariant_mismatch": "4/5",
  "alt_mismatch_pattern": "T>A at variant; correlated T>A and C>A secondary mismatches at -1,-1,+9,+3,+11,+20 rel-positions across reads, mostly BQ 11; ref context T-rich (TTATTC...)",
  "ref_baseq_distribution": "n=90 median=37 p10=27 p25=32 frac<20=0.033 frac<25=0.067",
  "normal_low_bq_reads_at_site": [{"qname": "984f8f2767", "base": "G", "bq": 22, "mapq": 49, "start": 95038093}],
  "strand_fwd_frac_ref_reads": 0.39,
  "strand_fwd_frac_alt_reads": 1.0,
}
out = dict(base)
out["derived_features_by_agent_copy"] = derived
out["custom_extractor"] = custom
out["custom_extractor_note"] = ("VAR0045_extractor.py: copy of shared extract_pileup_features.py plus "
  "full per-read table (QNAME hash, read1/read2, mate start, read length), molecule-level QNAME collapse, "
  "ref-read NM baseline with +/-10bp window comparison, alt-read mismatch position/context dump, "
  "normal low-BQ reads. VAR0045_extra.py/VAR0045_extra2.py: read-length and strand structure, alt-read "
  "mismatch geometry, short-vs-long ref read mismatch confound check, ref BQ distribution, ref context.")
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0045/evidence.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print("merged keys:", list(out.keys()))
