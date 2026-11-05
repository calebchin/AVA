import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor
CHROM, POS0 = "chr14", 85048685 - 1
tb = open_tumor()
for read in tb.fetch(CHROM, POS0, POS0 + 1):
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            qp_at = qp; break
    else:
        continue
    if read.seq[qp_at] == "A":
        seq = read.seq; quals = read.query_qualities
        print(f"{read.query_name} len={len(seq)} strand={'-' if read.is_reverse else '+'}")
        print("  read seq:", seq)
        print("  BQ      :", " ".join(str(q) for q in quals))
tb.close()
