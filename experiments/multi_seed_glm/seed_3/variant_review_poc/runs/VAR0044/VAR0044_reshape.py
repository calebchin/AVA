#!/usr/bin/env python
# VAR0044 derivative: compare ref vs alt reads on (strand x end-distance bucket),
# plus BQ-vs-enddist for alt reads. Tumor only.
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor
from collections import Counter

CHROM, POS, REF, ALT = "chr22", 30118352, "A", "G"
fh = open_tumor()
buckets = Counter()
alt_detail = []
for r in fh.fetch(CHROM, POS - 1, POS):
    if r.is_secondary or r.is_supplementary:
        continue
    pos0 = POS - 1
    if r.reference_start > pos0 or r.reference_end <= pos0:
        continue
    try:
        base = r.query_sequence[pos0 - r.reference_start]
    except Exception:
        continue
    if base not in ("A", "C", "G", "T"):
        continue
    q = r.query_qualities[pos0 - r.reference_start]
    read_len = r.reference_end - r.reference_start
    dist_to_end = r.reference_end - 1 - pos0  # how far from the 3' genomic end of the aligned block
    grp = "alt-G" if base == ALT else ("ref-A" if base == REF else "other")
    strand = "-" if r.is_reverse else "+"
    b = ("<=3" if dist_to_end <= 3 else "4-10" if dist_to_end <= 10 else "11-30" if dist_to_end <= 30 else ">30")
    buckets[(grp, strand, b)] += 1
    if grp == "alt-G":
        alt_detail.append((strand, q, dist_to_end))
fh.close()
for k in sorted(buckets):
    print(k, buckets[k])
print("alt detail (strand, BQ, dist_to_genomic_3prime):", alt_detail)