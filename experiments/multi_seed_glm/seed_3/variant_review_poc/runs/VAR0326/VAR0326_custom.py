import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

chrom, pos, ref, alt = "chr7", 115563236, "C", "T"
p0 = pos - 1

t = open_tumor()
# the alt read: full mismatch detail
for read in t.fetch(chrom, p0, p0+1):
    if read.is_secondary or read.is_supplementary or read.is_duplicate: continue
    seq = read.query_sequence
    qua = read.query_qualities
    if seq is None: continue
    aligned = read.get_aligned_pairs(matches_only=True)
    bases = [(rp, b) for rp, b in ((rp, seq[qp]) for qp, rp in aligned if qp is not None)]
    mism = [(rp, b, qua[qp]) for qp, rp in aligned if qp is not None and seq[qp] != ref]
    if any(b == alt for rp, b, q in mism if rp == p0):
        print("ALT READ:", read.query_name, "flag", read.flag, "start", read.reference_start, "end", read.reference_end)
        print("  cigar", read.cigarstring, "len", read.infer_query_length(), "insert_size", read.template_length)
        print("  base@pos idx within read:", [i for i,(qp,rp) in enumerate(aligned) if rp==p0], "of", len(aligned))
        print("  all mismatches:", mism)

# neighbor context: nearby non-reference mismatches across all tumor reads in +/-50bp window (potential nearby artifact/mapping issue)
win = 50
from collections import Counter
cnt = Counter()
nreads = 0
for read in t.fetch(chrom, p0-win, p0+win+1):
    if read.is_secondary or read.is_supplementary: continue
    nreads += 1
    seq = read.query_sequence
    if seq is None: continue
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if qp is not None and seq[qp] != "C":
            cnt[rp - p0] += 1
print("window reads:", nreads, "non-C offset counts (top 15):", cnt.most_common(15))
t.close()

n = open_normal()
cnt2 = Counter()
n2 = 0
for read in n.fetch(chrom, p0-win, p0+win+1):
    if read.is_secondary or read.is_supplementary: continue
    n2 += 1
    seq = read.query_sequence
    if seq is None: continue
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if qp is not None and seq[qp] != "C":
            cnt2[rp - p0] += 1
print("normal window reads:", n2, "non-C offsets top 10:", cnt2.most_common(10))
n.close()
