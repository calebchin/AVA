import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam, collections

CHROM = "chr10"
POS0 = 131853140  # 0-based of 1-based 131853141

fh = open_tumor()
# pileup exact per-base counts for window 131853136-131853147 (1-based)
for p in range(131853136, 131853148):
    col = collections.Counter()
    for pr in fh.pileup(CHROM, p - 1, p, truncate=True, stepper="nofilter", max_depth=10000):
        for prd in pr.pileups:
            if not prd.is_refskip and not prd.is_del:
                col[prd.alignment.query_sequence[prd.query_position].upper() if prd.query_position is not None else "?"] += 1
    print("POS", p, dict(col))

print("---- reads supporting T at 131853141 ----")
f = open_tumor()
for r in f.fetch(CHROM, POS0, POS0 + 1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    qpos = r.reference_start
    idx = POS0 - qpos
    if 0 <= idx < r.query_length and r.query_sequence[idx].upper() == "T":
        print("read", r.query_name, "cigar", r.cigarstring, "len", r.query_length, "idx0", idx, "strand", "-" if r.is_reverse else "+", "start", r.reference_start, "mate", r.next_reference_start)
print("---- reads with T at 131853140 (1-based) ----")
for r in f.fetch(CHROM, POS0 - 1, POS0):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    idx = (POS0 - 1) - r.reference_start
    if 0 <= idx < r.query_length and r.query_sequence[idx].upper() == "T":
        print("read", r.query_name, "cigar", r.cigarstring, "len", r.query_length, "strand", "-" if r.is_reverse else "+", "start", r.reference_start)
f.close()