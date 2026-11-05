# Base composition at specific offsets + CIGAR / indel inspection
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr3", 75808337, "G", "A"
POS0 = POS - 1
LO, HI = POS0 - 80, POS0 + 80

for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print(f"== {name} ==")
    base_at = {}
    for a in bam.fetch(CHROM, LO, HI + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        qseq = a.query_sequence.upper()
        qual = a.query_qualities
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None:
                continue
            d = rp - POS0
            if d in (0, -1, -32, -49, -52):
                b = qseq[qp]
                bq = qual[qp] if qual is not None else None
                base_at.setdefault(d, []).append((b, bq, a.mapping_quality, a.is_reverse))
    for d in (0, -1, -32, -49, -52):
        obs = base_at.get(d, [])
        c = Counter(b for b, *_ in obs)
        hi_bq = Counter(b for b, bq, _, _ in obs if bq is not None and bq >= 30)
        print(f"offset {d:+d} (pos {POS+d}): all={dict(c)}  BQ>=30 only={dict(hi_bq)}")
        if d in (0, -1):
            for b in c:
                mqs = [m for bb, bq, m, rev in obs if bb == b]
                revs = sum(1 for bb, bq, m, rev in obs if bb == b and rev)
                tot = sum(1 for bb, bq, m, rev in obs if bb == b)
                print(f"    base {b}: n={tot} MQ med={sorted(mqs)[len(mqs)//2]} rev={revs}")
    # CIGARs of reads carrying ALT at locus
    print("-- ALT-carrying reads CIGAR --")
    for a in bam.fetch(CHROM, LO, HI + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        qseq = a.query_sequence.upper()
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == POS0 and qp is not None and qseq[qp] == ALT:
                print(f"  start={a.reference_start+1} cig={a.cigarstring} MQ={a.mapping_quality} rev={a.is_reverse} NM={a.get_tag('NM') if a.has_tag('NM') else '-'} len={a.query_length}")
                break
    bam.close()