import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

chrom = "chr11"
locus0 = 1873866
fh = open_tumor()
window = set(range(locus0 - 15, locus0 + 16))

cons = {}
n_reads = 0
for r in fh.fetch(chrom, locus0 - 40, locus0 + 40):
    if r.is_unmapped or r.mapping_quality < 30:
        continue
    if r.has_tag("NM") and r.get_tag("NM") != 0:
        continue
    rpos = r.get_reference_positions(full_length=True)
    seq = r.query_sequence
    if rpos is None or seq is None:
        continue
    n_reads += 1
    for i, p in enumerate(rpos):
        if p is None or p not in window:
            continue
        c = cons.setdefault(p, Counter())
        c[seq[i]] += 1

print("reads contributed:", n_reads, "positions with data:", len(cons))
for p in sorted(window):
    c = cons.get(p)
    if c:
        val, cnt = c.most_common(1)[0]
        print(p + 1, val, cnt, "total", sum(c.values()))