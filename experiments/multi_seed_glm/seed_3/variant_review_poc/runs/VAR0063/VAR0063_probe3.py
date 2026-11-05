import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

chrom, pos = "chr11", 1873867
locus0 = pos - 1
fh = open_tumor()

# 1) Derive reference context by consensus from high-quality NM=0 reads.
window = list(range(locus0 - 15, locus0 + 15))
cons = {}
for r in fh.fetch(chrom, locus0 - 15, locus0 + 15):
    if r.is_unmapped or r.mapping_quality < 30:
        continue
    if r.has_tag("NM") and r.get_tag("NM") != 0:
        continue
    rpos = r.get_reference_positions(full_length=True)
    seq = r.query_sequence
    for i, p in enumerate(rpos):
        if p in window:
            cons.setdefault(p, Counter())[seq[i]]
ctx = []
for p in window:
    c = cons.get(p)
    if c:
        ctx.append("%d:%s" % (p + 1, c.most_common(1)[0][0]))
print("derived ref context (pos:base):")
print(" ".join(ctx))

# 2) For each alt read, print first 15 aligned bases with the positions they map to.
print()
for r in fh.fetch(chrom, locus0, locus0 + 1):
    if r.is_unmapped:
        continue
    rpos = r.get_reference_positions(full_length=True)
    seq = r.query_sequence
    quals = list(r.query_qualities) if r.query_qualities is not None else []
    if locus0 not in set(rpos):
        continue
    b_idx = rpos.index(locus0)
    if seq[b_idx] != "G":
        continue
    n = min(15, len(seq) - b_idx)
    read15 = seq[b_idx:b_idx + n]
    pos15 = [p + 1 for p in rpos[b_idx:b_idx + n]]
    print("ALT read flag=%d mapq=%d | read bases: %s" % (r.flag, r.mapping_quality, read15))
    print("   mapped refs : %s" % ([p - (pos - 1) for p in pos15],))  # offset rel. to locus, 0 = locus
    # consensus bases at those ref positions
    cons15 = "".join(cons.get(p, {}).most_common(1)[0][0] if cons.get(p) else "?" for p in rpos[b_idx:b_idx + n])
    print("   ref consensus %s  (offset rel locus = %s)" % (cons15, [p - (pos - 1) for p in pos15]))

# 3) Check for any reads anywhere in a wider window that carry G at the locus
#    (e.g., reads that were excluded by the primary filter).
print()
print("wider-window scan (1873660-1874060) for G at locus:")
w = list(range(locus0 - 200, locus0 + 200))
g_reads, a_reads = [], []
for r in fh.fetch(chrom, locus0 - 200, locus0 + 200):
    if r.is_unmapped:
        continue
    rpos = r.get_reference_positions(full_length=True)
    if rpos is None or locus0 not in set(rpos):
        continue
    seq = r.query_sequence
    b = seq[rpos.index(locus0)]
    if b == "G":
        g_reads.append((r.query_name, r.reference_start, r.flag, r.mapping_quality))
print("G-bearing reads:", g_reads)