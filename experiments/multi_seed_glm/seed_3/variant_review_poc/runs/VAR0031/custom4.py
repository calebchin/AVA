import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
from collections import Counter

CHROM, POS = "chr2", 73231719
for bam, label in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    ctxs = []
    for r in bam.fetch(CHROM, POS-15, POS+16):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or not r.query_sequence:
            continue
        pairs = dict((rp, qp) for qp, rp in r.get_aligned_pairs() if rp is not None)
        if all((p in pairs and pairs[p] is not None) for p in range(POS-15, POS+16)):
            qp0, qp1 = pairs[POS-15], pairs[POS+15]
            ctxs.append(r.query_sequence[qp0:qp1+1])
    for c, n in Counter(ctxs).most_common(3):
        print(f"{label} ctx({len(c)}): {c}  x{n}")
    bam.close()
