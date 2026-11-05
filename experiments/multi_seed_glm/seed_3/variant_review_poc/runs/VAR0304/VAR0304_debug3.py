import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor
fh = open_tumor()
POS = 54239110
spans = 0
for read in fh.fetch("chr18", POS-60, POS+60):
    s = read.reference_start
    e = s + read.reference_length  # end (0-based, exclusive)
    if s <= POS < e:
        spans += 1
        if spans <= 3:
            rps = [rp for rp, qp in read.get_aligned_pairs(matches_only=True)]
            print("span read", read.query_name, "fwd", read.is_forward, "refstart", s, "refend", e,
                  "rp_min", min(rps), "rp_max", max(rps), "n_pairs", len(rps),
                  "has_POS", POS in rps, "del?", 'D' in read.cigarstring if read.cigarstring else '?', read.cigarstring[:40])
print("spans", spans)
