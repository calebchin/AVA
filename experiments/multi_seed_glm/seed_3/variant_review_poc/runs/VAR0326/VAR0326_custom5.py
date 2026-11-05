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
    qua = read.query_qualities
    if seq is None: continue
    print("has_NM:", read.has_tag("NM"), "NM:", read.get_tag("NM") if read.has_tag("NM") else None)
    print("quality string:", read.qual)
    qs = read.qualitystring
    print("qual len:", len(qs), "seq len:", len(seq))
    pairs = read.get_aligned_pairs(matches_only=True)
    print("aligned matches:", len(pairs))
    mm = [(rp - p0, seq[qp], consensus.get(rp, "?"), qua[qp]) for qp, rp in pairs if rp in consensus and rp != p0 and seq[qp] != consensus[rp]]
    print("mismatches vs consensus (excl variant):", mm)
    print("count:", len(mm))
t.close()
