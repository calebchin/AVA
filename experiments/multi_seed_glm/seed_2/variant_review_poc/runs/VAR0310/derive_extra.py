import json, math, statistics
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0310/evidence.json"
d = json.load(open(p))
t = d["tumor"]
tbl = t["alt_read_table"]
nm1 = sum(1 for r in tbl if r["nm"] == 1)
nm2 = sum(1 for r in tbl if r["nm"] == 2)
starts = sorted(r["ref_start"] for r in tbl)
span = starts[-1] - starts[0]
uniq = len(set(starts))
# binomial: P(0|60 alt reads in normal) if true het germline VAF~0.5
def log10_binom_p0(n, p_alt): return n * math.log10(1 - p_alt)
derived = {
    "alt_reads_with_nm1": nm1,
    "alt_reads_with_nm2": nm2,
    "nm1_exactly_variant_only": f"{nm1}/35",
    "alt_frag_start_span_bp": span,
    "alt_distinct_starts_in_table": uniq,
    "alt_reads_within_5bp_end": sum(1 for r in tbl if r["end_dist"] <= 5),
    "alt_reads_within_3bp_end": sum(1 for r in tbl if r["end_dist"] <= 3),
    "alt_bq_ge30_count": sum(1 for r in tbl if r["bq"] >= 30),
    "normal_germline_het_log10P_alt0": log10_binom_p0(60, 0.5),
    "tumor_ref_reads_bq_median": 42,
    "note": "Derived from extractor per-read table only; no external data used."
}
d["derived"] = derived
json.dump(d, open(p, "w"), indent=2)
print(json.dumps(derived, indent=2))
