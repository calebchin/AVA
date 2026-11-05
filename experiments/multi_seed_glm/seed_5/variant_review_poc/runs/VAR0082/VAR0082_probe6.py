import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
chrom, pos0 = "chr9", 32260558-1
h = open_tumor()

# build consensus from ref reads over region 32260500-32260620
lo, hi = 32260500, 32260620
cons = {}  # rpos -> list of (base, bq, strand)
for r in h.fetch(chrom, pos0, pos0+1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
    seq = r.query_sequence; qua = r.query_qualities
    off = next((q for q, rp in r.get_aligned_pairs(matches_only=True) if rp == pos0), None)
    if off is None or (seq and seq[off] != 'A'): continue   # ref reads only
    rev = r.is_reverse
    for q, rp in r.get_aligned_pairs(matches_only=True):
        if rp is None or q is None: continue
        if lo <= rp < hi:
            cons.setdefault(rp, []).append((seq[q], qua[q], rev))

consensus = {}
for rp, lst in cons.items():
    good = [x for x in lst if x[1] >= 20]
    pick = good if good else lst
    b = collections.Counter(x[0] for x in pick).most_common(1)[0]
    consensus[rp] = (b[0], len(pick))
print("consensus built for", len(consensus), "positions")
# print consensus around deletion hotspot later

def seqmap(r):
    # map query pos -> ref pos for aligned; list of (qpos, rpos, base); also deletions
    aligned = []
    dels = []
    for op, ln in r.cigartuples:
        if op == 0:  # M
            pass
    return None

for r in h.fetch(chrom, pos0, pos0+1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
    seq = r.query_sequence
    off = next((q for q, rp in r.get_aligned_pairs(matches_only=True) if rp == pos0), None)
    if off is None: continue
    is_alt = seq[off] == 'C'
    if not is_alt: continue
    diffs = []
    # walk aligned pairs including D
    for q, rp in r.get_aligned_pairs():
        if rp is None:  # insertion in read
            continue
        if q is None:  # deletion vs ref
            cb = consensus.get(rp)
            diffs.append(("DEL", rp, None, cb[0] if cb else "?"))
            continue
        if not (lo <= rp < hi): continue
        cb = consensus.get(rp)
        if cb and seq[q] != cb[0]:
            diffs.append(("MM", rp, seq[q] + "/Q%d" % r.query_qualities[q], cb[0]))
        elif rp == pos0:
            diffs.append(("SITE", rp, seq[q] + "/Q%d" % r.query_qualities[q], cb[0] if cb else '?'))
    print("=== ALT READ", r.query_name, "cigar", r.cigarstring)
    for d in diffs: print("   ", d)
