import json
obj = {
  "variant_id": "VAR0315",
  "verdict": "real",
  "p_real": 0.97,
  "confidence": "high",
  "decisive_features": [
    "tumor 45/68 alt reads (VAF 0.662) with balanced strands 25 fwd / 20 rev, Fisher strand-bias p=0.803",
    "normal 0/41 alt reads (all 41 ref G, median BQ 42, MQ 60) at depth 41 - germline-het excluded at P~5e-13",
    "alt base-quality median 42 (min 22, none <20) vs ref median 42; alt MQ median 60, min 40, MQ0=0",
    "alt reads from 33 distinct fragment starts of 45; only 2 duplicates, 0 secondary/supplementary",
    "custom +/-12bp check: alt reads mean 0.064 off-consensus mismatches (max 1 of 47 reads), locus embedded in flat reference-matching pileup in normal, 0 soft-clips"
  ],
  "justification": "45 alt-bearing tumor reads vs 23 ref (VAF 0.662) with clean two-strand support (25 fwd / 20 rev, Fisher p=0.803), solid base quality (median 42, none <20) and mapping quality (median 60, min 40, zero MQ0). Alt bases are spread across read positions (median end-distance 24bp, only 2 of 45 within 5bp of an end) and come from 33 distinct fragment starts; only 2 duplicate/0 secondary-supp reads. NM is median 1 max 2 (the variant itself plus zero-to-one incidental mismatches), softclip=0. My custom +/-12bp consensus check found alt reads carry a mean of 0.064 extra mismatches (max 1) and the normal pileup matches the reference perfectly, excluding a mis-mapped/misalignment region. Normal shows 0 alt in 41 reads - a het germline allele is essentially excluded and even low-level normal alt is bounded to ~7%. No artifact signature present.",
  "key_features": {
    "tumor_depth": 68, "tumor_ref": 23, "tumor_alt": 45, "tumor_vaf": 0.6618,
    "alt_strand_fwd": 25, "alt_strand_rev": 20, "strand_bias_fisher_p": 0.80298,
    "ref_strand_fwd": 12, "ref_strand_rev": 11,
    "alt_baseq_median": 42.0, "alt_baseq_min": 22.0, "alt_baseq_lt20": 0,
    "ref_baseq_median": 42.0,
    "alt_mapq_median": 60.0, "alt_mapq_min": 40.0, "alt_mapq0": 0,
    "alt_within_5bp_of_end": 2, "alt_frac_near_end_5bp": 0.044,
    "alt_median_end_dist": 24.0,
    "alt_nm_median": 1.0, "alt_nm_max": 2.0, "alt_softclip_max": 0,
    "alt_distinct_fragment_starts": 33, "alt_frac_distinct_starts": 0.733,
    "alt_duplicate_reads": 2, "alt_secondary_or_supp_reads": 0,
    "normal_depth": 41, "normal_alt": 0, "normal_vaf": 0.0, "normal_ref_bq_median": 42.0, "normal_ref_mq_median": 60.0,
    "derived_tumor_alt_off_consensus_mean": 0.064, "derived_tumor_alt_off_consensus_max": 1,
    "derived_normal_all_reads_off_consensus_max": 0
  }
}
with open("adjudication.json","w") as fh:
    trace = open("reasoning_trace.txt").read()
    json.dump({"reasoning_trace": trace, "verdict_object": obj}, fh, indent=2)
print(json.dumps(obj, indent=2)[:200])
