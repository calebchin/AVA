import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
from collections import Counter

chrom, pos, ref, alt = "chr7", 115563236, "C", "T"
p0 = pos - 1

t = open_tumor()
for read in t.fetch(chrom, p0, p0+1):
    if read.is_secondary or read.is_supplementary or read.is_duplicate: continue
    seq = read.query_sequence
    qua = read.query_qualities
    if seq is None: continue
    aligned = read.get_aligned_pairs(matches_only=True)
    mism = [(rp, seq[qp], qua[qp]) for qp, rp in aligned if qp is not None and seq[qp] != ref]
    if any(rp == p0 and b == alt for rp, b, q in mism):
        print("ALT READ:", read.query_name, "flag", read.flag, "start", read.reference_start,
              "end", read.reference_end, "tlen", read.template_length, "mate_start", read.next_reference_start)
        print("  cigar:", read.cigarstring)
        print("  alt offset in read:", [i for i,(qp,rp) in enumerate(aligned) if rp==p0], "read len:", len(aligned))
        print("  mismatches (pos, base, bq):", mism)

win = 50
cnt, nreads = Counter(), 0
for read in t.fetch(chrom, p0-win, p0+win+1):
    if read.is_secondary or read.is_supplementary: continue
    nreads += 1
    seq = read.query_sequence
    if seq is None: continue
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if qp is not None and seq[qp] != "C":
            cnt[rp - p0] += 1
print("TUMOR window reads:", nreads, " non-C counts by offset (offset, n):", cnt.most_common(15))
t.close()

n = open_normal()
cnt2, n2 = Counter(), 0
for read in n.fetch(chrom, p0-win, p0+win+1):
    if read.is_secondary or read.is_supplementary: continue
    n2 += 1
    seq = read.query_sequence
    if seq is None: continue
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if qp is not None and seq[qp] != "C":
            cnt2[rp - p0] += 1
print("NORMAL window reads:", n2, " non-C counts by offset (offset, n):", cnt2.most_common(10))
n.close()
