"""Mate-level test for VAR0141 chr16:1268483 G>A.
For each read covering the locus, use next_reference_start (mate position) and the
full qname to identify mates, then check what base the mate carries at the locus.
If a fragment has both mates overlapping the site and they disagree, that read's
base call is suspect (single-molecule end artifact).
"""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr16", 1268482  # 0-based
W = 400


def base_at(r):
    seq = r.query_sequence
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == POS:
            return seq[qp].upper(), int(r.query_qualities[qp])
    return None, None


def run(sample, af):
    print("=" * 70)
    print(sample.upper())
    reads = [r for r in af.fetch(CHROM, POS, POS + 1) if not r.is_secondary and not r.is_supplementary and not r.is_unmapped]
    # index primary reads by full name
    by_name = {}
    for r in af.fetch(CHROM, POS - W, POS + W):
        by_name.setdefault(r.query_name, []).append(r)
    alts = []
    frags = {}
    for r in reads:
        b, q = base_at(r)
        key = (r.query_name, r.is_read1)
        if b == "A":
            alts.append((r, q))
            # find mate
            mates = by_name.get(r.query_name, [])
            for m in mates:
                if m.is_read1 != r.is_read1:
                    mb, mq = base_at(m)
                    cov = m.reference_start <= POS < (m.reference_end or 0)
                    print(f"ALT read {r.query_name} R{'1' if r.is_read1 else '2'} strand={'R' if r.is_reverse else 'F'} "
                          f"enddist_right={((r.reference_end or 0)-1)-POS} enddist_left={POS-r.reference_start} "
                          f"cigar={r.cigarstring} NM={r.get_tag('NM') if r.has_tag('NM') else '-'}")
                    print(f"   MATE {m.query_name} R{'1' if m.is_read1 else '2'} covers_pos={cov} base={mb} BQ={mq} "
                          f"start={m.reference_start+1} end={m.reference_end} MQ={m.mapping_quality} "
                          f"cigar={m.cigarstring} NM={m.get_tag('NM') if m.has_tag('NM') else '-'}")
    # agreement stats: fragments with both mates covering the site
    agree = Counter()
    for name, rs in by_name.items():
        primary = [m for m in rs if not m.is_secondary and not m.is_supplementary]
        r1 = [m for m in primary if m.is_read1]
        r2 = [m for m in primary if not m.is_read1]
        for a in r1:
            for b in r2:
                ba, _ = base_at(a)
                bb, _ = base_at(b)
                if ba is None or bb is None:
                    continue
                agree[tuple(sorted((ba, bb)))] += 1
    print(f"mate-agreement at site (R1,R2 sorted pairs), tumor: {dict(agree)}")


run("tumor", open_tumor())
run("normal", open_normal())