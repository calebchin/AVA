import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0319/evidence.json"
ev = json.load(open(p))
ev["derived_features"] = {
  "note": "Derived from custom scripts (custom_view.py, mate_check2.py, mismatch_ctx.py, len_dist.py) built on scripts/bam_access; shared extractor unmodified, output identical.",
  "tumor_ref_read_len_median": 122,
  "tumor_ref_read_len_lt80_frac": 0.135,
  "tumor_alt_read_len_lt80_count": 4,
  "tumor_alt_read_lengths": [55, 57, 63, 66, 107],
  "tumor_alt_read_end_dist_readbp": [4, 7, 14, 18, 19],
  "tumor_alt_reads_near_same_genomic_right_end": 4,
  "tumor_ref_reads_mapq_lt10": 0,
  "tumor_ref_reads_mapq_min": 27,
  "tumor_ref_reads_nm_ge2": 0,
  "tumor_alt_reads_nm_ge2": 3,
  "tumor_alt_extra_mismatch_rel_positions": [[-81], [-11], [], [], [-10]],
  "tumor_alt_shared_mismatches": "none (extra mismatches scattered; not a shared misaligned haplotype)",
  "tumor_mates_covering_site": 0,
  "tumor_alt_mate_mapq": [39, 39, None, None, 13],
  "normal_alt_read_mapq": 15,
  "normal_ref_reads_mapq_lt10": 0,
  "pileup_context_minus60_to_plus60": "single-read minor alleles only at 6 other positions (1 read each); no other stacked allele",
  "p_all5_alt_reverse_given_ref_strand_mix": 0.0205
}
json.dump(ev, open(p, "w"), indent=2)
print("evidence.json updated,", len(ev["derived_features"]), "derived fields")
