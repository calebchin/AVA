import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
CHROM, POS0 = "chr7", 53260314 - 1
for tag, bam in (("TUMOR", bam_access.open_tumor()), ("NORMAL", bam_access.open_normal())):
    counters = collections.Counter()
    n = 0
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None or aln.is_secondary or aln.is_supplementary or aln.is_duplicate: continue
            seq, qlen = aln.query_sequence, aln.query_length or len(aln.query_sequence)
            lo, hi = max(0, qpos-10), min(qlen, qpos+11)
            counters[seq[lo:hi]] += 1
            n += 1
    print(f"== {tag} local +-10bp query-window per read (n={n}) ==")
    for s, c in counters.most_common():
        print(f"  {c:4d}  {s}")
        print("         " + (" " * 10) + "^")
    bam.close()
