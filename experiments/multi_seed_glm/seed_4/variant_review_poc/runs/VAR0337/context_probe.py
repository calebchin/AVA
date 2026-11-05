import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
CHROM, POS1 = "chr10", 66126573
POS0 = POS1 - 1
bam = bam_access.open_normal()  # normal is all-ref, gives consensus context
seq = {}
for col in bam.pileup(CHROM, POS0-12, POS0+13, stepper="nofilter", max_depth=1_000_000,
                      min_base_quality=0, ignore_overlaps=True):
    c = collections.Counter()
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_qcfail: continue
        qp = pr.query_position
        if qp is None: continue
        c[aln.query_sequence[qp].upper()] += 1
    seq[col.reference_pos + 1] = c.most_common(1)[0][0]
ctx = "".join(seq.get(p, "?") for p in range(POS1-12, POS1+13))
print("NORMAL consensus 12bp each side (center='^'):", ctx[:12], "^", ctx[13:], "center:", seq.get(POS1))
