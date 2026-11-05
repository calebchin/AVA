import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr7"
SITE = 53260314
LO, HI = 53260250, 53260380  # 1-based window for damage-signature scan

def consensus(bam, positions):
    ref = {}
    for p in positions:
        cnt = collections.Counter()
        for read in bam.fetch(CHROM, p - 1, p):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                continue
            pairs = dict((rpos, qpos) for (qpos, rpos) in read.get_aligned_pairs(matches_only=True))
            if (p - 1) in pairs:
                cnt[read.query_sequence[pairs[p - 1]]] += 1
        ref[p] = cnt.most_common(1)[0][0] if cnt else "N"
    return ref

positions = list(range(LO, HI))
t = open_tumor()
ref = consensus(t, positions)

# damage signature: for minor-allele observations, record (ref>alt, read orientation)
sig = collections.Counter()
pos_detail = []
for p in positions:
    obs = []
    for read in t.fetch(CHROM, p - 1, p):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        pairs = dict((rpos, qpos) for (qpos, rpos) in read.get_aligned_pairs(matches_only=True))
        if (p - 1) in pairs:
            q = pairs[p - 1]
            obs.append((read.query_sequence[q], read.query_qualities[q], "-" if read.is_reverse else "+", read))
    c = collections.Counter(o[0] for o in obs)
    top, n = c.most_common(1)[0]
    minor = [(b, q, s, r) for (b, q, s, r) in obs if b != top]
    minor = [m for m in minor if m[0] != "N"]
    if minor:
        for (b, q, s, r) in minor:
            pair = (top if s == "+" else {"A": "T", "T": "A", "C": "G", "G": "C"}.get(top, top)) + ">" + (b if s == "+" else {"A": "T", "T": "A", "C": "G", "G": "C"}.get(b, b))
            strandclass = ("fwd-read" if s == "+" else "rev-read")
            sig[(pair, strandclass)] += 1
            pos_detail.append((p, top, b, q, s, r.query_name[-8:], r.is_read1, r.query_length))
print("damage-signature table (ref>alt by read strand class), tumor +/-130bp:")
for k in sorted(sig, key=sig.get, reverse=True):
    if sig[k] >= 2:
        print("  ", k, sig[k])
print()
print("low-BQ (q<20) minor alleles by ref>alt pair & strand:")
sig2 = collections.Counter()
for (p, top, b, q, s, qn, r1, rl) in pos_detail:
    if q < 20:
        sig2[(top, b, s)] += 1
for k in sorted(sig2, key=sig2.get, reverse=True):
    print("  ", k, sig2[k])
print()
print("all minor-allele events in window (pos, ref, alt, BQ, strand, readlen, is_read1):")
for ev in pos_detail:
    print("  ", ev)