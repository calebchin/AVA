#!/usr/bin/env python
"""Error-mass model + context for VAR0111.

At the locus, sum over all primary (non-dup/secondary/supp/qcfail) covering reads
of 10^(-BQ/10) = expected number of erroneous bases in the pileup. Compare with
observed non-ref base counts (A with bq>=30 vs BQ<30). Also print the local
consensus sequence context (from ref reads) for -20..+20bp.
"""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 28190250, "G", "A"
POS0 = POS1 - 1
WIN = 40


def base_at(aln, pos0):
    for q, r in aln.get_aligned_pairs():
        if r == pos0:
            if q is None:
                return None, None
            b = aln.query_sequence[q].upper() if aln.query_sequence else None
            bq = int(aln.query_qualities[q]) if aln.query_qualities else None
            return b, bq
    return None, None


def read_seq_segment(aln):
    """Return list of (ref_pos, base, bq) for aligned pairs spanning locus-40..locus+40."""
    seg = []
    for q, r in aln.get_aligned_pairs():
        if r is None or q is None:
            continue
        if POS0 - WIN <= r <= POS0 + WIN:
            b = aln.query_sequence[q].upper() if aln.query_sequence else None
            bq = int(aln.query_qualities[q]) if aln.query_qualities else None
            seg.append((r, b, bq))
    return seg


def dump(bam, tag):
    reads = []
    for aln in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        b, bq = base_at(aln, POS0)
        reads.append((aln, b, bq, aln.is_reverse, aln.mapping_quality))
    prim = [(a, b, bq, rev, mq) for (a, b, bq, rev, mq) in reads if b is not None]
    err_mass = sum(10 ** (-(bq or 0) / 10.0) for (_, b, bq, _, _) in prim)
    nonref = [(b, bq) for (_, b, bq, _, _) in prim if b != REF]
    nonref_mq60 = [(b, bq) for (b, bq, rev, mq) in [(x[1], x[2], x[3], x[4]) for x in prim if x[1] != REF] if True]
    print(f"== {tag.upper()} ==")
    print(f" primary covering: n={len(prim)}  depth={len(prim)}")
    print(f" error mass (sum 10^(-BQ/10)) over pileup: {err_mass:.2f} expected erroneous bases")
    print(f" observed non-ref bases: n={len(nonref)}  {collections.Counter(b for b,_ in nonref)}")
    print(f" non-ref BQ>=30: {[(b,bq) for b,bq in nonref if bq>=30]}")
    print(f" non-ref BQ<30 : {sorted([(bq) for b,bq in nonref if bq<30])}")
    print(f" ref reads with BQ<30: {len([1 for (_, b, bq, _, _) in prim if b==REF and bq<30])}"
          f" of {len(prim)};  BQ<25: {len([1 for (_, b, bq, _, _) in prim if b==REF and bq<25])}")
    # strand-aware consensus context from reads with BQ>=30 at locus
    col = {r: collections.Counter() for r in range(POS0 - WIN, POS0 + WIN + 1)}
    for (a, b0, bq0, rev, mq) in prim:
        if bq0 is not None and bq0 >= 30 and mq >= 20:
            for (r, b, bq) in read_seq_segment(a):
                col[r][b] += 1
    lo = POS0 - WIN; hi = POS0 + WIN
    ctx = []
    for r in range(lo, hi + 1):
        m = col[r].most_common()
        ctx.append(m[0][0] if m and m[0][1] >= 3 else ".")
    print(" context [locus-40..locus+40] (consensus of HQ reads, '.'=insufficient):")
    s = "".join(ctx)
    print("   " + s[0:POS0 - lo] + "[" + REF + "/" + ALT + "]" + s[POS0 - lo + 1:])
    # count A bases in the +/-40 window among the same HQ reads (context error check)
    tot_A = sum(v.get(ALT, 0) for v in col.values())
    print(f" total {ALT} bases in +/-40bp window (HQ reads): {tot_A}")


for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    dump(bam, name)
    bam.close()