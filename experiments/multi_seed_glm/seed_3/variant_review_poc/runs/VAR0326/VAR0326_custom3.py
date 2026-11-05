import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
from collections import Counter

chrom, pos, ref, alt = "chr7", 115563236, "C", "T"
p0 = pos - 1
win = 60

t = open_tumor()
# build consensus from tumor pileup (majority base per offset)
cols = {}
for read in t.fetch(chrom, p0-win, p0+win+1):
    if read.is_secondary or read.is_supplementary: continue
    seq = read.query_sequence
    if seq is None: continue
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if qp is not None:
            cols.setdefault(rp, Counter())[seq[qp]] += 1
consensus = {rp: c.most_common(1)[0][0] for rp, c in cols.items()}
print("consensus at variant pos:", consensus[p0], " (should be C/T-majority)")

alt_read_mism = []
for read in t.fetch(chrom, p0, p0+1):
    if read.is_secondary or read.is_supplementary or read.is_duplicate: continue
    seq = read.query_sequence
    qua = read.query_qualities
    if seq is None: continue
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if qp is not None and rp in consensus and seq[qp] != consensus[rp]:
            alt_read_mism.append((rp - p0, seq[qp], consensus[rp], qua[qp]))
print("ALT READ mismatches vs consensus (offset, read_base, cons_base, bq):", alt_read_mism)

# global extra-mismatch rate: distribution of per-read extra mismatches (excluding variant site) in tumor window
dist = Counter()
nn = 0
for read in t.fetch(chrom, p0-win, p0+win+1):
    if read.is_secondary or read.is_supplementary: continue
    seq = read.query_sequence
    if seq is None: continue
    mm = sum(1 for qp, rp in read.get_aligned_pairs(matches_only=True)
             if qp is not None and rp in consensus and rp != p0 and seq[qp] != consensus[rp])
    dist[mm] += 1
    nn += 1
print("TUMOR per-read extra-mismatch histogram:", sorted(dist.items()), "n=", nn)
t.close()

n = open_normal()
distn = Counter(); nn2 = 0
for read in n.fetch(chrom, p0-win, p0+win+1):
    if read.is_secondary or read.is_supplementary: continue
    seq = read.query_sequence
    if seq is None: continue
    mm = sum(1 for qp, rp in read.get_aligned_pairs(matches_only=True)
             if qp is not None and rp in consensus and rp != p0 and seq[qp] != consensus[rp])
    distn[mm] += 1; nn2 += 1
print("NORMAL per-read extra-mismatch histogram:", sorted(distn.items()), "n=", nn2)
n.close()
