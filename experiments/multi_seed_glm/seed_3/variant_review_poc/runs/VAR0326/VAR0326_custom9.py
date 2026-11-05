import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor
from collections import Counter

chrom, pos = "chr7", 115563236
p0 = pos - 1
win = 50
t = open_tumor()

def build_consensus(skip_dup):
    cols = {}
    for read in t.fetch(chrom, p0-win, p0+win+1):
        if read.is_secondary or read.is_supplementary: continue
        if skip_dup and read.is_duplicate: continue
        seq = read.query_sequence
        if seq is None: continue
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if qp is not None:
                cols.setdefault(rp, Counter())[seq[qp]] += 1
    return {rp: c.most_common(1)[0][0] for rp, c in cols.items()}, cols

cons1, c1 = build_consensus(False)   # duplicates included (like custom3)
cons2, c2 = build_consensus(True)    # duplicates excluded (like custom6)
diff = [rp for rp in set(cons1) | set(cons2) if cons1.get(rp) != cons2.get(rp)]
print("consensus disagreements incl vs excl dups:", [(rp-p0, cons1.get(rp), cons2.get(rp)) for rp in sorted(diff)])

# duplicate reads' behavior at those offsets
for read in t.fetch(chrom, p0-win, p0+win+1):
    if read.is_duplicate:
        print("DUP read:", read.query_name, "start", read.reference_start, "bq_first", read.query_qualities[0], "len", read.query_length)
t.close()
