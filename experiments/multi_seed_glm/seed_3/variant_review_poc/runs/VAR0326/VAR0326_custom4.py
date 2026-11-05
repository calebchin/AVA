import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
from collections import Counter

chrom, pos = "chr7", 115563236
p0 = pos - 1
win = 60

t = open_tumor()
cols = {}
nprim = ndup = 0
for read in t.fetch(chrom, p0-win, p0+win+1):
    if read.is_secondary or read.is_supplementary: continue
    if read.is_duplicate: ndup += 1
    nprim += 1
    seq = read.query_sequence
    if seq is None: continue
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if qp is not None:
            cols.setdefault(rp, Counter())[seq[qp]] += 1

for rp in range(p0-26, p0+7):
    c = cols.get(rp, Counter())
    tot = sum(c.values())
    top = ", ".join(f"{b}:{n}" for b, n in c.most_common(4))
    print(f"tumor offset {rp-p0:+d}: tot={tot:4d}  {top}")
print("tumor window duplicate-flagged reads:", ndup, "primary-ish:", nprim)

# alt read identities
for read in t.fetch(chrom, p0, p0+1):
    if read.is_secondary or read.is_supplementary or read.is_duplicate: continue
    seq = read.query_sequence
    if seq is None: continue
    aln = read.get_aligned_pairs(matches_only=True)
    local = "".join(b for qp, rp in aln if rp is not None and p0-26 <= rp <= p0+6 and seq[qp] not in ("",))
    print("ALT READ local bases (-26..+6):", local)
t.close()

n = open_normal()
colsn = {}
for read in n.fetch(chrom, p0-win, p0+win+1):
    if read.is_secondary or read.is_supplementary: continue
    seq = read.query_sequence
    if seq is None: continue
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if qp is not None:
            colsn.setdefault(rp, Counter())[seq[qp]] += 1
for rp in range(p0-3, p0+8):
    c = colsn.get(rp, Counter())
    top = ", ".join(f"{b}:{x}" for b, x in c.most_common(3))
    print(f"normal offset {rp-p0:+d}: tot={sum(c.values()):3d}  {top}")
n.close()
