import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

chrom, pos = "chr11", 1873867
locus0 = pos - 1
fh = open_tumor()

window = set(range(locus0 - 15, locus0 + 16))
cons = {}
for r in fh.fetch(chrom, locus0 - 40, locus0 + 40):
    if r.is_unmapped or r.mapping_quality < 30:
        continue
    if r.has_tag("NM") and r.get_tag("NM") != 0:
        continue
    rpos = r.get_reference_positions(full_length=True)
    if rpos is None:
        continue
    seq = r.query_sequence
    for i, p in enumerate(rpos):
        if p is None or p not in window:
            continue
        b = seq[i] if i < len(seq) else None
        if b:
            cons.setdefault(p, Counter())[b]

ctx = []
for p in window:
    c = cons.get(p)
    tot = sum(c.values()) if c else 0
    m = c.most_common(1)[0] if c and c.most_common(1) else ("?", 0)
    ctx.append("%s:%s(%d)" % (p + 1, m[0], m[1]))
print("ref consensus 1873852-1873883:")
print(" ".join(ctx))

print()
print("alt reads: first 15 bases vs ref consensus at mapped positions")
for r in fh.fetch(chrom, locus0, locus0 + 1):
    if r.is_unmapped or r.reference_start != locus0:
        continue
    rpos = r.get_reference_positions(full_length=True)
    seq = r.query_sequence
    n = 15
    read15 = seq[:n]
    ref15 = "".join(cons.get(p, {}).most_common(1)[0][0] if cons.get(p) and cons[p].most_common(1) else "?" for p in rpos[:n])
    mm = sum(1 for a, b in zip(read15, ref15) if a != b and b != "?")
    print("flag=%3d mq=%2d read15=%s ref15=%s mismatches_in_first15=%d" % (r.flag, r.mapping_quality, read15, ref15, mm))

print()
print("ref (A-bearing) reads at locus: read-context bases around locus")
for r in fh.fetch(chrom, locus0, locus0 + 1):
    if r.is_unmapped or r.reference_start == locus0:
        continue
    rpos = r.get_reference_positions(full_length=True)
    seq = r.query_sequence
    b = seq[rpos.index(locus0)]
    if b != "A":
        continue
    i = rpos.index(locus0)
    s = seq[max(0, i - 6):i + 7]
    print("flag=%3d mq=%2d start=%d idx=%d context=%s" % (r.flag, r.mapping_quality, r.reference_start, i, s))