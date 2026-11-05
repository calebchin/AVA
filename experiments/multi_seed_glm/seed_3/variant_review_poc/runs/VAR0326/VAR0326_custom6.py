import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor
from collections import Counter

chrom, pos = "chr7", 115563236
p0 = pos - 1
win = 60

t = open_tumor()
cols = {}
for read in t.fetch(chrom, p0-win, p0+win+1):
    if read.is_secondary or read.is_supplementary or read.is_duplicate: continue
    seq = read.query_sequence
    if seq is None: continue
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if qp is not None:
            cols.setdefault(rp, Counter())[seq[qp]] += 1
consensus = {rp: c.most_common(1)[0][0] for rp, c in cols.items()}

for read in t.fetch(chrom, p0, p0+1):
    if read.is_secondary or read.is_supplementary or read.is_duplicate: continue
    seq = read.query_sequence
    if seq is None: continue
    # find read base at variant position
    base = None
    idx = None
    for i, (qp, rp) in enumerate(read.get_aligned_pairs(matches_only=True)):
        if rp == p0:
            base = seq[qp]; idx = qp
    if base != "T":
        continue
    print("ALT READ", read.query_name)
    print("NM:", read.get_tag("NM"))
    print("BQs full:", list(read.query_qualities))
    pairs = read.get_aligned_pairs(matches_only=True)
    mm = [(rp - p0, seq[qp], consensus.get(rp, "?"), read.query_qualities[qp])
          for qp, rp in pairs if rp in consensus and rp != p0 and seq[qp] != consensus[rp]]
    print("mismatches vs consensus (excl variant pos):", len(mm))
    for m in mm: print("   ", m)
    # what does the read look like at p0+1
    nxt = [(rp - p0, seq[qp]) for qp, rp in pairs if rp in (p0, p0+1)]
    print("bases at p0,p0+1:", nxt)
t.close()
