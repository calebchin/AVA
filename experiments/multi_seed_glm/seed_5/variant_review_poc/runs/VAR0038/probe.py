import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
CHROM, POS1 = "chr8", 112935314
POS0 = POS1 - 1
bt = bam_access.open_tumor()
kinds = collections.Counter()
found = 0
for r in bt.fetch(CHROM, POS0, POS1):
    kinds[("dup" if r.is_duplicate else "prim",)] += 1
    for rp, qp in r.get_aligned_pairs():
        if rp == POS0:
            found += 1
            break
print("reads:", sum(kinds.values()), kinds, "with qpos at variant:", found)
print("is cram?", bt.is_cram)
