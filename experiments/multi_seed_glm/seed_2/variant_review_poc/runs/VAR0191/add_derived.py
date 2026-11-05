import json, math

p_ev = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0191/evidence.json"
with open(p_ev) as f:
    ev = json.load(f)

t = ev["tumor"]
n = ev["normal"]

vaf = t["vaf_from_reads"]          # 14/185
alt, depth = t["alt_count"], t["primary_depth"]
n_depth = n["primary_depth"]

def binom_pmf0(k, nn, p):
    return (1.0 - p) ** nn

# P(no alt reads in normal | true VAF == tumor read-level VAF)
p_norm_absent = binom_pmf0(0, n_depth, vaf)
# P(0 alt in normal | true VAF >= 2/185)
p_norm_absent_vaf2 = binom_pmf0(0, n_depth, 2.0 / depth)

# two-sided binomial for alt count vs ref count under equal-error model is not
# meaningful; instead report a 95% Wilson CI on tumor VAF.
z = 1.96
ph = alt / depth
den = 1 + z * z / depth
ctr = (ph + z * z / (2 * depth)) / den
hw = z * math.sqrt(ph * (1 - ph) / depth + z * z / (4 * depth * depth)) / den
vaf_lo, vaf_hi = max(0.0, ctr - hw), min(1.0, ctr + hw)

# normal detection power: expected alt reads if VAF were the lower CI bound
exp_alt_at_lo = vaf_lo * n_depth

# artifact-context check: ref-strand balance in tumor (ref f/r) vs alt f/r
ref_f, ref_r = t["ref_strand_fwd"], t["ref_strand_rev"]
alt_f, alt_r = t["alt_strand_fwd"], t["alt_strand_rev"]

ev["adjudicator_derived"] = {
    "note": "computed by a private copy (add_derived.py) from the extractor evidence; no external data used",
    "tumor_vaf_95pct_wilson_ci": [round(vaf_lo, 4), round(vaf_hi, 4)],
    "normal_p_zero_alt_if_vaf_equals_tumor_vaf": round(p_norm_absent, 5),
    "normal_p_zero_alt_if_vaf_at_low_ci_bound": round(p_norm_absent_vaf2, 5),
    "expected_normal_alt_reads_at_low_ci_bound": round(exp_alt_at_lo, 2),
    "alt_dup_fraction": round(t["alt_duplicate_reads"] / alt, 3),
    "alt_reads_with_nm_gt1": sum(1 for r in t["alt_read_table"] if r["nm"] > 1),
    "alt_reads_within_5bp_of_end_list_positions": [r["end_dist"] for r in t["alt_read_table"] if r["end_dist"] <= 5],
    "ref_strand_fwd_rev_ratio": round(ref_f / max(ref_r, 1), 3),
    "alt_strand_fwd_rev_ratio": round(alt_f / max(alt_r, 1), 3),
    "alt_unique_starts_minus_dups": t["alt_distinct_fragment_starts"],
}

with open(p_ev, "w") as f:
    json.dump(ev, f, indent=2)
print("merged derived features")
print(json.dumps(ev["adjudicator_derived"], indent=2))