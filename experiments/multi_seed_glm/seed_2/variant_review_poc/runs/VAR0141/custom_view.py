"""Custom read-level view for VAR0141 chr16:1268483 G>A.
Dumps per-read detail in a window, plus ref-vs-alt comparison stats the base
extractor does not compute (mate info, per-read mismatch positions, context).
"""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam
from collections import Counter

CHROM, POS, REF, ALT = "chr16", 1268482, "G", "A"  # 0-based POS for pysam

def build_consensus(reads):
    from collections import defaultdict
    bases = defaultdict(Counter)
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            bases[rp][seq[qp].upper()] += 1
    cons = {}
    for rp, c in bases.items():
        cons[rp] = c.most_common(1)[0][0]
    return cons

def detail(sample, af):
    print("=" * 80)
    print(sample.upper())
    # fetch a small window
    win = 40
    reads = list(af.fetch(CHROM, POS - win, POS + win + 1))
    print(f"reads overlapping window [{POS-win+1},{POS+win+1}]: {len(reads)}")
    alts = []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        # reference-covered position of interest
        if r.reference_start > POS or r.reference_end is None or r.reference_end <= POS:
            continue
        # walk pairs to get ref position -> read base
        seq_ok = None
        try:
            seq = r.query_sequence
            qual = r.query_qualities
        except Exception:
            seq, qual = None, None
        pairs = r.get_aligned_pairs(matches_only=True)
        pos2base = {}
        for qp, rp in pairs:
            if rp == POS:
                b = seq[qp] if seq is not None else None
                q = int(qual[qp]) if qual is not None else None
                pos2base = (b, q)
        if pos2base and pos2base[0] is not None:
            b, q = pos2base
        else:
            # deletion at site
            b, q = "*", None
        # distance from read ends (to covered ref positions)
        d_start = POS - r.reference_start
        d_end = r.reference_end - 1 - POS
        if b is not None and b.upper() == ALT:
            alts.append(r)
        line = (f"{r.query_name[:24]:24s} {'F' if not r.is_reverse else 'R'} "
                f"{'R1' if r.is_read1 else 'R2'} start={r.reference_start+1} end={r.reference_end} "
                f"enddist_left={d_start} enddist_right={d_end} MQ={r.mapping_quality} "
                f"NM={r.get_tag('NM') if r.has_tag('NM') else '-'} "
                f"base={b if b is not None else '*'} BQ={q if q is not None else '-'} "
                f"cigar={r.cigarstring} clip={r.cigartuples[0][1] if r.cigartuples[0][0]==4 else 0}/"
                f"{r.cigartuples[-1][1] if r.cigartuples[-1][0]==4 else 0} "
                f"mate={'rev' if r.mate_is_reverse else 'fwd'}")
        print(line)
    # mismatch positions within alt reads
    print("\n--- ALT READ mismatch map (window +/- 40) ---")
    # consensus reference built from reads (majority base per position, all reads in window)
    cons = build_consensus(reads)
    for r in alts:
        seq = r.query_sequence
        pairs = r.get_aligned_pairs(matches_only=True)
        mm = []
        for qp, rp in pairs:
            refb = cons[rp].upper()
            readb = seq[qp].upper()
            if refb != readb:
                mm.append((rp + 1, refb, readb, int(r.query_qualities[qp])))
        print(f"{r.query_name[:24]} {'R' if r.is_reverse else 'F'} mismatches={len(mm)}: {mm}")
    # context at site
    print("--- reference context pos-5..pos+5 ---")
    print("".join(cons.get(p, "N") for p in range(POS - 5, POS + 6)))
    # base composition at position for all reads with base calls
    cnt = Counter()
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if r.reference_start > POS or r.reference_end is None or r.reference_end <= POS:
            continue
        seq = r.query_sequence
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS:
                cnt[(('F' if not r.is_reverse else 'R'), seq[qp].upper())] += 1
    print(f"base composition at {POS+1}: {dict(cnt)}")
    # nearby alt-bearing positions across window (any other low-freq positions?)
    print("\n--- low-frequency non-ref bases across window (fwd/rev split) ---")
    win_pairs = {}
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            refb = cons[rp].upper()
            readb = seq[qp].upper()
            if refb != readb:
                key = (rp + 1, readb)
                win_pairs.setdefault(key, Counter())[('F' if not r.is_reverse else 'R')] += 1
    for key in sorted(win_pairs):
        print(f"  {key}: {dict(win_pairs[key])}")

t = open_tumor()
n = open_normal()
detail("tumor", t)
detail("normal", n)