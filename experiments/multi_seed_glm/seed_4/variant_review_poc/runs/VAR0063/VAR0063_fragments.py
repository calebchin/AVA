"""Second custom pass for VAR0063: fragment-level analysis.

Questions:
 1. Do the mates of alt-supporting fragments cover the variant too, and what base do
    the mates call there? (overlapping-pair / single-molecule check)
 2. Is read-start 1873866(0-based) systematically common (alignment boundary), or
    unique to the alt fragments?
 3. Wider context: base composition / start histogram in +/-200bp, error profile of
    leftmost bases.
"""
import os, sys, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from VAR0063_bam_access import open_tumor, open_normal

CHROM, POS1, REF, ALT = "chr11", 1873867, "A", "G"
POS0 = POS1 - 1


def base_at(read, p0):
    qpos = read.get_reference_positions()
    for i, rp in enumerate(qpos):
        if rp == p0:
            return read.query_sequence[i], read.query_qualities[i]
    return None, None


for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bam = opener()
    print(f"===== {label} =====")
    # start-coordinate histogram over reads covering the variant or its flanks
    starts = collections.Counter()
    alt_names, alt_info = [], []
    reads = list(bam.fetch(CHROM, POS0 - 60, POS0 + 60))
    for r in reads:
        if r.is_secondary or r.is_supplementary:
            continue
        starts[(r.reference_start, '-' if r.is_reverse else '+')] += 1
        b, q = base_at(r, POS0)
        if b == ALT:
            alt_names.append(r.query_name)
            alt_info.append((r.query_name, r.reference_start, r.is_reverse, r.next_reference_start,
                             r.query_length, r.cigarstring, q))
    print("start histogram (start0,strand):count covering +/-60bp:")
    for k, v in sorted(starts.items()):
        print(f"  {k}: {v}")
    print(f"\n{ALT}-supporting reads this window: {len(alt_names)}")
    for n, s, rev, mpos, qlen, cig, q in alt_info:
        print(f"  {n} start0={s} rev={rev} qlen={qlen} cigar={cig} BQ={q} mate0={mpos}")
    # fetch mates of alt reads
    print("\nMates of alt reads:")
    idx = bam.fetch(CHROM, POS0 - 60, POS0 + 60)
    byname = collections.defaultdict(list)
    for r in idx:
        byname[r.query_name].append(r)
    # mates may lie outside this window: use mate reference start to fetch them
    for n, s, rev, mpos, qlen, cig, q in alt_info:
        mate_hits = [r for r in byname.get(n, []) if r.reference_start != s or r.is_reverse != rev]
        if not mate_hits and mpos is not None:
            try:
                mate_hits = [r for r in bam.fetch(CHROM, mpos, mpos + 1) if r.query_name == n and not r.is_secondary and not r.is_supplementary]
            except Exception as e:
                mate_hits = []
        for m in mate_hits:
            b, bq = base_at(m, POS0)
            print(f"  mate of {n}: start0={m.reference_start} rev={m.is_reverse} "
                  f"cov={m.reference_start}-{m.reference_end} cigar={m.cigarstring} "
                  f"base@var={b} BQ={bq}")
        if not mate_hits:
            print(f"  mate of {n}: not fetched (mate0={mpos})")