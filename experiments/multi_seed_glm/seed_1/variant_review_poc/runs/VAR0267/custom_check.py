"""Custom read-level checks for VAR0267 chr5:157631833 G>A."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr5"
POS0 = 157631833 - 1  # 0-based
REF, ALT = "G", "A"
WIN = 12  # bp around locus for local context


def cigar_blocks(read):
    """Return list of (ref_pos0, read_offset, length, op) for M/=/X ops."""
    out = []
    rp = read.reference_start
    ro = 0
    for op, ln in read.cigartuples or []:
        if op in (0, 7, 8):
            out.append((rp, ro, ln))
            rp += ln
            ro += ln
        elif op in (2, 3):  # D / N
            rp += ln
        elif op == 1:  # I
            ro += ln
        elif op == 4:  # S
            ro += ln
        elif op == 5 or op == 6:
            pass
    return out


def summarize(path_label, fh):
    print(f"=== {path_label} ===")
    seqs = {}
    indel_reads = []
    reads_at = []
    for read in fh.fetch(CHROM, POS0 - 200, POS0 + 200):
        # map read offset at locus
        off = None
        rp = read.reference_start
        ro = 0
        d = read.query_qualities
        for op, ln in read.cigartuples or []:
            if op in (0, 7, 8):
                if rp <= POS0 < rp + ln:
                    off = ro + (POS0 - rp)
                    end_dist = min(POS0 - rp, rp + ln - 1 - POS0)
                    # also distance to both read ends (query coords)
                    qlen = read.query_length
                    q_end_dist = min(off, qlen - 1 - off)
                    break
                rp += ln
                ro += ln
            elif op in (2, 3):
                if rp <= POS0 < rp + ln:
                    break  # deleted/skipped at locus
                rp += ln
            elif op == 1:
                ro += ln
        if off is None:
            continue
        base = read.query_sequence[off]
        bq = d[off]
        reads_at.append((read.query_name if read.query_name else "?", base, bq,
                         read.mapping_quality, read.is_reverse, read.reference_start,
                         base == ALT, read.cigarstring))
        if base == ALT:
            seqs[read.query_name] = base
            # check for indel CIGAR ops within WIN bp of locus
            rp = read.reference_start
            for op, ln in read.cigartuples or []:
                if op in (1, 2) and abs(rp - POS0) <= WIN:
                    indel_reads.append((read.query_name, "I" if op == 1 else "D",
                                        ln, rp - POS0))
                if op in (0, 7, 8):
                    rp += ln
                elif op in (2, 3):
                    rp += ln
    n_alt = sum(1 for r in reads_at if r[6])
    print(f"depth={len(reads_at)} alt={n_alt}")
    for r in reads_at:
        if r[6]:
            print(f"  ALT {r[0][:26]} base={r[1]} bq={r[2]} mq={r[3]} "
                  f"strand={'-' if r[4] else '+'} start={r[5]} qend_dist_ok cigar={r[7]}")
    print(f"indel ops within {WIN}bp on alt reads: {indel_reads if indel_reads else 'none'}")
    # local context: sequence of locus region from a high-depth window (from REF reads)
    from collections import Counter
    ctx_fwd = Counter()
    for read in fh.fetch(CHROM, POS0 - WIN, POS0 + WIN):
        rp = read.reference_start
        ro = 0
        for op, ln in read.cigartuples or []:
            if op in (0, 7, 8):
                if rp <= POS0 < rp + ln:
                    off = ro + (POS0 - rp)
                    if off - WIN >= 0 and off + WIN < read.query_length:
                        ctx_fwd[read.query_sequence[off - WIN: off + WIN + 1]] += 1
                rp += ln
                ro += ln
            elif op in (2, 3):
                rp += ln
            elif op == 1:
                ro += ln
    print(f"top local context (window ±{WIN}bp, ref-read seqs):")
    for s, c in ctx_fwd.most_common(4):
        center = s[WIN]
        print(f"  {c}x ...{s[WIN-8:WIN]}[{center}]{s[WIN+1:WIN+9]}... ref(center)={center==REF}")
    return reads_at


t = summarize("TUMOR", open_tumor())
n = summarize("NORMAL", open_normal())
# normal alt count specifically