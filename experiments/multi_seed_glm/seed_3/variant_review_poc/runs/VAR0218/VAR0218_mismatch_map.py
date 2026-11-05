import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

POS = 17845756; CHROM = "chr1"
# Build consensus from ref reads
consensus = collections.defaultdict(collections.Counter)
records = []
for r in open_tumor().fetch(CHROM, POS-100, POS+100):
    if r.is_secondary or r.is_supplementary: continue
    if r.cigartuples is None or r.query_sequence is None: continue
    records.append(r)
    rp = r.reference_start; qi = 0
    for ctype, clen in r.cigartuples:
        if ctype in (0,7,8):
            for i in range(clen):
                consensus[rp+i][r.query_sequence[qi+i]] += 1
            rp += clen; qi += clen
        elif ctype == 1: qi += clen
        elif ctype == 2: rp += clen
        elif ctype in (4,5,6): qi += clen
cons = {p: (c.most_common(1)[0][0], c.total(), c.most_common(1)[0][1]) for p, c in consensus.items()}
cov_at = cons.get(POS-1, ('?',0,0)); print("consensus at POS:", cov_at)

for r in records:
    rp = r.reference_start; qi = 0; mism = []
    for ctype, clen in r.cigartuples:
        if ctype in (7,): rp += clen; qi += clen
        elif ctype in (0,8):
            for i in range(clen):
                p = rp+i; b = r.query_sequence[qi+i]; q = r.query_qualities[qi+i]
                c = cons.get(p)
                if c and b != c[0] and c[1] > 5 and c[2] > 0.6:
                    mism.append((p+1, b, c[0], q))
            rp += clen; qi += clen
        elif ctype == 1:
            qi += clen; mism.append(("ins", clen, None, None))
        elif ctype == 2:
            mism.append(("del", clen, rp+1, None)); rp += clen
        elif ctype in (4,5,6): qi += clen
    base_at = None
    rp2 = r.reference_start; qi2 = 0
    for ctype, clen in r.cigartuples:
        if ctype in (0,7,8):
            if rp2 <= POS-1 < rp2+clen:
                base_at = r.query_sequence[qi2+(POS-1-rp2)]; break
            rp2 += clen; qi2 += clen
        elif ctype == 1: qi2 += clen
        elif ctype == 2: rp2 += clen
        elif ctype in (4,5,6): qi2 += clen
    if base_at is None or (base_at != "G"): continue
    tag = "DUP " if r.is_duplicate else "alt "
    print(tag, r.query_name[:30], "start=%d len(aligned_read)=%d" % (r.reference_start+1, len(r.query_sequence)))
    for m in mism:
        d = "" if isinstance(m[0], int) else ""
        print("    ", m)
