import sys, os
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam, bam_access

CHROM, POS0, FLANK = "chr5", 77993444 - 1, 120

def norm_consensus(bam):
    cons = {}
    for col in bam.pileup(CHROM, POS0-FLANK, POS0+FLANK, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        c = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate: continue
            if pr.query_position is not None and aln.query_sequence is not None:
                c[aln.query_sequence[pr.query_position].upper()] += 1
        if c:
            cons[col.reference_pos] = c.most_common(1)[0][0]
    return cons

def tumor_mm(bam, cons):
    mmpos = Counter()  # offset from locus
    reads_mm = 0; reads_tot = 0
    extra = Counter()
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate: continue
            reads_tot += 1
            pairs = [p for p in aln.get_aligned_pairs() if p[0] is not None and p[1] is not None]
            m = []
            for qp, rp in pairs:
                q = aln.query_sequence[qp].upper()
                r = cons.get(rp)
                if r and q != r and abs(rp - POS0) >= 3:  # exclude the C>G itself (offset 0)
                    m.append(rp - POS0)
            if m:
                reads_mm += 1
            for o in set(m):
                extra[o] += 1
    return reads_tot, reads_mm, dict(sorted(extra.items()))

bt = bam_access.open_tumor()
cons = norm_consensus(bt)
bn = bam_access.open_normal()
consN = norm_consensus(bn)
same = sum(1 for p, b in cons.items() if consN.get(p) == b)
print(f"consensus identical tumor-vs-normal at {same}/{len(cons)} window positions; diffs: {[ (p-POS0+1, cons[p], consN[p]) for p in cons if consN.get(p) != cons[p] ]}")
tot, nmm, extra = tumor_mm(bt, cons)
print(f"TUMOR reads at locus: {tot}; with extra mismatch(es) (excl. C>G +-3): {nmm}; per-offset read counts: {extra}")
bts = bt; bt.close(); bn.close()
