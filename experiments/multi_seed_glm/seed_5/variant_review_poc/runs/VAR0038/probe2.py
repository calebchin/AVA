import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
CHROM, POS1 = "chr8", 112935314
POS0 = POS1 - 1
bt = bam_access.open_tumor()
for i, r in enumerate(bt.fetch(CHROM, POS0, POS1)):
    print("ref_start:", r.reference_start, "ref_end:", r.reference_end, "cigar:", r.cigarstring[:40])
    pairs = r.get_aligned_pairs()
    rps = [p[0] for p in pairs if p[0] is not None]
    print("  rp range:", min(rps), max(rps), "n pairs:", len(pairs))
    if i >= 2:
        break
