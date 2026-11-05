import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
CHROM, POS = "chr12", 11468314
fh = open_tumor()
# wider consensus: use tumor coverage 20+
counts = collections.defaultdict(collections.Counter)
for r in fh.fetch(CHROM, POS-200, POS+200):
    if r.mapping_quality < 20 or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
    for p, b in zip(r.get_reference_positions(), r.query_sequence): counts[p][b] += 1
cons = {p: c.most_common(1)[0][0] for p, c in counts.items() if sum(c.values()) >= 20}
cov = {p: sum(c.values()) for p, c in counts.items()}

for target in ['16996:19934', '7932:20338', '23543:12076', '18397:31572', '14093:42191']:
    for r in fh.fetch(CHROM, POS-200, POS+200):
        if r.mapping_quality < 20 or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        if not r.query_name.endswith(target): continue
        print(r.query_name, "cigar", r.cigarstring, "NM", r.get_tag('NM'), "start", r.reference_start, "end", r.reference_end)
        for qi, ref in r.get_aligned_pairs():
            if ref is None or qi is None: 
                ev = "DEL" if ref is not None and qi is None else "INS"
                print("  ", ev, "off%+d" % ((ref-POS) if ref is not None else -999))
                continue
            b = r.query_sequence[qi]
            if ref in cons and b != cons[ref]:
                print("   MM off%+d %s->%s bq%d cov%d" % (ref-POS, cons[ref], b, r.query_qualities[qi], cov.get(ref)))
            elif ref not in cons:
                print("   noCons ref=%d off%+d read=%s bq%d cov=%s" % (ref, ref-POS, b, r.query_qualities[qi], cov.get(ref)))
        print()
