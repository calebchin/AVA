import json
ev = json.load(open("evidence.json"))
ev["derived_features"] = {
  "note": "Derived byVAR0046_extractor.py / extra scans (custom pysam pileup via bam_access).",
  "custom_changes": "Copied shared extractor unmodified to VAR0046_extractor.py; added two standalone scans: (1) alt-read aligned spans, (2) NM histogram of ref vs alt reads in tumor and normal.",
  "tumor_alt_read_aligned_spans": [[42794880,42794992],[42794910,42795018],[42794917,42795027],[42794921,42795046],[42794923,42794976],[42794927,42795001],[42794934,42795021],[42794936,42795044],[42794943,42795078],[42794951,42795061]],
  "tumor_spread_of_alt_fragment_starts_bp": 71,
  "tumor_nm_hist_all_reads": {"0":84,"1":9,"2":3},
  "tumor_ref_nm_hist": {"0":84,"1":1,"2":1},
  "tumor_alt_reads_with_nm1_only": 8,
  "tumor_alt_reads_with_nm2": 2,
  "normal_ref_nm_hist": {"0":71,"1":8},
  "normal_background_mismatch_rate_per_read": 0.1026,
  "interpretation": "All 10 alt reads have NM>=1 attributable to the variant itself; only 2 carry one additional mismatch, matching background. Alt fragment starts spread over 71bp; no duplicate stack, no misalignment/soft-clip signature."
}
json.dump(ev, open("evidence.json","w"), indent=2)
print("ok")
