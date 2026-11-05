import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
CHROM, POS = "chr12", 11468314
P2 = 11468414
for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    c = collections.Counter(); cov=0
    for r in fh.fetch(CHROM, P2, P2+1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        pos = r.get_reference_positions()
        if P2 not in pos: continue
        b = r.query_sequence[pos.index(P2)]
        c[b]+=1; cov+=1
    print(name, "cov@11468414:", cov, dict(c))
