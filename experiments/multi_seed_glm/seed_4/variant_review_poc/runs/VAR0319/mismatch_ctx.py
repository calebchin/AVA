import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM = "chr7"; POS0 = 150016449
bam = bam_access.open_tumor()

# 1) collect reads spanning site, base at site
reads = []
for r in bam.fetch(CHROM, POS0-1, POS0+2):
    if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
    if not r.query_sequence: continue
    rp = r.get_reference_positions()
    idx = None
    for i,p in enumerate(rp):
        if p == POS0: idx = i; break
    if idx is None: continue
    reads.append((r.query_name, r.query_sequence, r.query_qualities, rp, r.is_reverse, r.mapping_quality))
bam.close()

alt = [x for x in reads if x[1] is not None and x[1][  [i for i,p in enumerate(x[3]) if p==POS0][0] ] == "C"]
print("n spanning:", len(reads), "n alt:", len(alt))

def consense(spanset):
    # majority base per reference position
    cols = collections.defaultdict(collections.Counter)
    for qn, seq, qu, rp, rev, mq in reads:
        for i,p in enumerate(rp):
            cols[p][ (seq[i], qu[i], "R" if p==POS0 else "") ]
    return cols

# consensus base across ALL spanning reads per position in +/-60
cols = collections.defaultdict(collections.Counter)
for qn, seq, qu, rp, rev, mq in reads:
    for i,p in enumerate(rp):
        cols[p][seq[i]] += 1

print("\n--- per-position minor alleles (tumor, +/-60bp), only positions with >=1 non-major:")
for p in sorted(cols):
    if abs(p-POS0) > 60: continue
    c = cols[p]
    maj, mjc = c.most_common(1)[0]
    minors = {b:n for b,n in c.items() if b != maj}
    if p == POS0:
        print("  %d SITE base=%s count=%d minors=%s" % (p+1, maj, mjc, minors))
        continue
    if minors:
        wh = []
        for qn, seq, qu, rp, rev, mq in reads:
            ii = [i for i,q in enumerate(rp) if q==p]
            if ii and seq[ii[0]] != maj:
                wh.append(qn[:20])
        print("  %d base=%s count=%d minors=%s from-reads=%s" % (p+1, maj, mjc, minors, wh))

print("\n--- alt reads: all mismatch positions (base != consensus majority) relative to site:")
for qn, seq, qu, rp, rev, mq in alt:
    mm = []
    for i,p in enumerate(rp):
        maj = cols[p].most_common(1)[0][0]
        if seq[i] != maj:
            mm.append(p-POS0)
    print("  qn=%s strand=%s mq=%d site_dist_in_read=%s mismatches(rel)=%s bq_at_site=%s" % (
        qn[:20], "R" if rev else "F", mq, min([i for i,p in enumerate(rp) if p==POS0][0], len(seq)-1-[i for i,p in enumerate(rp) if p==POS0][0]), mm, qu[[i for i,p in enumerate(rp) if p==POS0][0]]))
