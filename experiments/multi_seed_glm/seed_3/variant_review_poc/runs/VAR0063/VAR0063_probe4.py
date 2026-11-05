import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

chrom, pos = "chr11", 1873867
locus0 = pos - 1
fh = open_tumor()

reads = list(fh.fetch(chrom, locus0 - 15, locus0 + 15))
print("reads fetched in +/-15 window:", len(reads))
window = set(range(locus0 - 15, locus0 + 15))
cons = {}
kept = 0
for r in reads:
    if r.is_unmapped:
        print("  unmapped:", r.query_name)
        continue
    rpos = r.get_reference_positions(full_length=True)
    print("  %s start=%d nm=%s mq=%d rpos_type=%s npos=%s" % (
        r.query_name[:30], r.reference_start, r.get_tag("NM") if r.has_tag("NM") else "NA",
        r.mapping_quality, type(rpos).__name__ if rpos is not None else "None",
        len(rpos) if rpos is not None else 0))
    if rpos is None or r.mapping_quality < 30:
        continue
    if r.has_tag("NM") and r.get_tag("NM") != 0:
        continue
    kept += 1
    seq = r.query_sequence
    for i, p in enumerate(rpos):
        if p in window:
            cons.setdefault(p, Counter())[seq[i]]
print("kept NM=0 MQ>=30 reads:", kept)
ctx = []
for p in sorted(cons):
    c = cons[p]
    ctx.append("%d:%s(%d/%d)" % (p + 1, c.most_common(1)[0][0], c.most_common(1)[0][1], sum(c.values())))
print("derived ref consensus (pos:base(count)): ", " ".join(ctx))