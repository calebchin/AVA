import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor

CHROM = "chr5"
POS = 77993444
POS0 = POS - 1

bam = open_tumor()
reads = list(bam.fetch(CHROM, POS0, POS0 + 1))
print("n reads:", len(reads))
r = reads[0]
print("name:", r.query_name, "start:", r.reference_start, "end:", r.reference_end)
print("cigar:", r.cigarstring)
print("MD:", r.get_tag("MD") if r.has_tag("MD") else None)
print("NM:", r.get_tag("NM") if r.has_tag("NM") else None)
pairs = r.get_aligned_pairs()
for i, (p, q) in enumerate(pairs):
    if p is not None and POS0 - 3 <= p <= POS0 + 5:
        print("pair refpos:", p, "qpos:", q, "base:", r.query_sequence[q] if q is not None else None)
# also print full seq snippet and aligned pairs count
print("seq len:", len(r.query_sequence))
print("first 20 pairs:", pairs[:20])
# find pair index at tgt
hit = [(p, q) for p, q in pairs if p == POS0]
print("pairs at target:", hit)
bam.close()