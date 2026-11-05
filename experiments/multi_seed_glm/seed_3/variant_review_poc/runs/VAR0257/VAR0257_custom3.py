import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr2", 137684812  # 1-based; the shared neighboring mismatch
p0 = POS - 1

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    c = Counter(); q_ = []
    n_indel = 0
    for r in opener().fetch(CHROM, p0 - 1, p0 + 1):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        for qq, rr in r.get_aligned_pairs(matches_only=True):
            if rr == p0:
                c[seq[qq].upper()] += 1
                if r.query_qualities:
                    q_.append(r.query_qualities[qq])
                break
        else:
            continue
        if any(i is not None for i in (1,)) and r.cigarstring and ('I' in r.cigarstring or 'D' in r.cigarstring):
            n_indel += 1
    q_ = sorted(q_) or [None]
    print(name, POS, "bases:", dict(c), f"BQ med={q_[len(q_)//2]}", f"reads_with_indel_near={n_indel}")