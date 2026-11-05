"""Simpler raw pileup over +/-10bp window, no complementation (BAM stores
query bases already aligned to the reference at matched positions)."""
import sys, json
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, HALF = "chr3", 116128879, 10

def pileup(bam):
    counts = defaultdict(Counter)
    reads = defaultdict(set)
    alt_ids = set()
    for read in bam.fetch(CHROM, POS - 1 - HALF, POS + HALF):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp is None or rp < POS - HALF or rp > POS + HALF:
                continue
            counts[rp][read.query_sequence[qp]] += 1
            reads[read.query_name].add(rp)
    return counts, reads

print("=== TUMOR window pileup (raw bases per position) ===")
tc, tr = pileup(open_tumor())
for rp in sorted(tc):
    mc = ", ".join(f"{b}:{n}" for b, n in tc[rp].most_common())
    print(rp, "tot", sum(tc[rp].values()), "|", mc)

print("=== NORMAL window pileup ===")
nc, nr = pileup(open_normal())
for rp in sorted(nc):
    mc = ", ".join(f"{b}:{n}" for b, n in nc[rp].most_common())
    print(rp, "tot", sum(nc[rp].values()), "|", mc)