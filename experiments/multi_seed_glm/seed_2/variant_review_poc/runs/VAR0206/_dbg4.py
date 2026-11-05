import sys, pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
print("pysam", pysam.__version__)
POS0 = 95717648
bt = bam_access.open_tumor()
sp = [a for a in bt.fetch("chr4", POS0-250, POS0+250) if (a.reference_start or 0) <= POS0 < (a.reference_end or 0)]
a = sp[0]
print("cigar:", a.cigarstring)
aps = a.get_aligned_pairs()
print("first pairs:", aps[:5], "last:", aps[-2:])
# manual base call at POS0 via query_position from pileup
for col in bt.pileup("chr4", POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0: continue
    n=0
    for pr in col.pileups:
        from collections import Counter
        pass
    cb = Counter()
    for pr in col.pileups:
        aln = pr.alignment
        qp = pr.query_position
        b = aln.query_sequence[qp].upper() if qp is not None and aln.query_sequence else None
        cb[b]+=1
    print("pileup base counts at POS0:", cb)
