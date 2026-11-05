import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor

POS0 = 17037973 - 1
bam = open_tumor()
reads = [r for r in bam.fetch("chr22", POS0, POS0 + 1) if not (r.is_secondary or r.is_supplementary or r.is_duplicate)]
n = 0
for r in reads:
    if r.reference_start <= POS0 < (r.reference_end or 0):
        pairs = [(q, rr) for q, rr in r.get_aligned_pairs() if rr == POS0]
        q = pairs[0][0] if pairs else None
        raw = r.query_sequence[q] if (q is not None and r.query_sequence) else None
        bq = r.query_qualities[q] if (q is not None and r.query_qualities) else None
        n += 1
        if n <= 8:
            print(r.query_name, "rev" if r.is_reverse else "fwd", "start", r.reference_start,
                  "end", r.reference_end, "qpos", q, "raw", raw, "bq", bq, "mapq", r.mapping_quality)
        # also check via full ref/aligned pair
print("total covering:", n)