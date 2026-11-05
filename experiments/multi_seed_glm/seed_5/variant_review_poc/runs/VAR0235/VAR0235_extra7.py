import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
CHROM, POS = "chr12", 11468314

def cons_of(fh):
    counts = collections.defaultdict(collections.Counter)
    for r in fh.fetch(CHROM, POS-200, POS+200):
        if r.mapping_quality < 20 or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        for p, b in zip(r.get_reference_positions(), r.query_sequence): counts[p][b] += 1
    return {p: c for p, c in counts.items()}

tc = cons_of(open_tumor())
nc = cons_of(open_normal())
common = sorted(set(tc) & set(nc))
print("pos(off)  tumorTop(count)  normalTop(count)  [differ?]")
for p in common:
    t = tc[p].most_common(1)[0]; n = nc[p].most_common(1)[0]
    if t[0] != n[0] and t[1] >= 15 and n[1] >= 15:
        print("  off%+d  tumor %s:%d  normal %s:%d  <<< DIFFER" % (p-POS, t[0], t[1], n[0], n[1]))

# For each of 4 mystery NM=2 alt reads, find second mismatch vs NORMAL consensus
norm_cons = {p: c.most_common(1)[0][0] for p, c in nc.items() if sum(c.values()) >= 15}
tum_cons  = {p: c.most_common(1)[0][0] for p, c in tc.items() if sum(c.values()) >= 20}
for target in ['16996:19934', '7932:20338', '23543:12076', '18397:31572', '5598:28812', '1527:7030']:
    fh = open_tumor()
    for r in fh.fetch(CHROM, POS-200, POS+200):
        if r.mapping_quality < 20 or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        if not r.query_name.endswith(target) or not r.cigarstring.endswith(('M',)) or r.reference_length < 100: continue
        if r.cigarstring in ('55M',): continue
        found = []
        for qi, ref in r.get_aligned_pairs():
            if qi is None or ref is None or ref == POS: continue
            b = r.query_sequence[qi]; q = r.query_qualities[qi]
            nref = norm_cons.get(ref); tref = tum_cons.get(ref)
            if nref is not None and b != nref and (tref is None or b == tref):
                found.append("off%+d norm%s read%s(matchTum%s) bq%d" % (ref-POS, nref, b, tref, q))
        print(target, r.cigarstring, "NM", r.get_tag('NM'), "->", found)
        break
