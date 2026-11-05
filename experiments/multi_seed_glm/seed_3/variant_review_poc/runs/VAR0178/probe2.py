import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr3"
for pos1 in [18745244, 18745247, 18745250, 18745251, 18745234]:
    p0 = pos1 - 1
    for bam, label in [(open_tumor(), "TUMOR"), (open_normal(), "NORMAL")]:
        b = {"A": [], "C": [], "G": [], "T": [], "N": []}
        fwd = Counter(); rev = Counter()
        for r in bam.fetch(CHROM, p0, p0 + 1):
            if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
                continue
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                if rp == p0:
                    qb = r.query_sequence[qp].upper()
                    bq = int(r.query_qualities[qp])
                    b[qb].append(bq)
                    if qb == "A":
                        (fwd if not r.is_reverse else rev)[qb] += 1
        print(f"{label} {pos1}: " + " ".join(f"{k}:{len(v)}(qmax={max(v) if v else 0})" for k, v in b.items()
              if len(v)), "| A fwd/rev:", fwd["A"], "/", rev["A"])