import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

def pileup(fh, chrom, pos0):
    c = collections.Counter()
    for read in fh.fetch(chrom, pos0, pos0 + 1):
        if read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        for q, r in read.get_aligned_pairs(matches_only=False):
            if r == pos0 and q is not None:
                b = read.query_sequence[q]
                bq = read.query_qualities[q]
                c[f"{b}|{'R' if read.is_reverse else 'F'}|bq{bq}"] += 1
                break
    return c

# 77064406 1-based = 77064405 0-based (the frequent T>C neighbor)
# and our locus 77064413 1-based = 77064412 0-based
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    for label, p in (("locus77064413", 77064412), ("neighbor77064406", 77064405)):
        c = pileup(fh, "chr7", p)
        tot = sum(v for k, v in c.items())
        print(f"-- {name} {label} (depth {tot})")
        for k, v in sorted(c.items()):
            print(f"   {k}: {v}")