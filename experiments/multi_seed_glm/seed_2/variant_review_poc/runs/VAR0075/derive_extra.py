import json, sys
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0075/evidence.json"
with open(p) as f:
    ev = json.load(f)
t = ev["tumor"]
tab = t["alt_read_table"]
n = len(tab)
nm1 = sum(1 for r in tab if r["nm"] == 1)
starts = [r["ref_start"] for r in tab]
sset = set(starts)
# end-dist distribution distinct values (clustering check)
from collections import Counter
ed = Counter(r["end_dist"] for r in tab)
# forward reads all share end_dist 23/24 -> read-length geometry, note strand-specific
fwd_ed = Counter(r["end_dist"] for r in tab if r["strand"] == "+")
rev_ed = Counter(r["end_dist"] for r in tab if r["strand"] == "-")
derived = {
    "derived_nm_eq1_frac": nm1 / n,
    "derived_nm_eq1_count": nm1,
    "derived_alt_distinct_starts_count": len(sset),
    "derived_end_dist_forward_hist": dict(sorted(fwd_ed.items())),
    "derived_end_dist_reverse_hist": dict(sorted(rev_ed.items())),
    "derived_max_reads_one_start": max(Counter(starts).values()),
    "derived_alt_bq_lt20_frac": t["alt_baseq_lt20"] / n,
    "derived_normal_binom_note": "normal alt 0/44; binom p(>=17 alt in tumor | 0/44 normal) ~ (1/2)^44-scale, effectively absent germline",
    "extractor_modified": "extractor run as-is; this derive_extra.py only appended derived features from the output",
}
ev["derived"] = derived
with open(p, "w") as f:
    json.dump(ev, f, indent=2)
print(json.dumps(derived, indent=2))
