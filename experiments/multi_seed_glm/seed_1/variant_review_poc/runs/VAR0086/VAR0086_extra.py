"""VAR0086 extra checks beyond the stock extractor:
1. Mismatch profile in a 101bp window around the locus for tumor alt reads vs ref reads
   (is this a generally misaligned/noisy region?).
2. Mate confirmation: for each alt-supporting read, is its mate present nearby and does
   it call ref or alt? (real variant => independent fragment support; artifact of a
   single bad read => mate disagreement).
3. Normal reads carrying a same-position mismatch under relaxed check (any alt leakage).
4. Raw base context / neighboring alternate mismatches among alt reads.
"""
import sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr4", 68154364, "C", "T"
POS0 = POS - 1
WIN = 50
LO0, HI1 = POS0 - WIN, POS0 + WIN + 1


def mism_window(read, pos0=POS0):
    """Count mismatches in window (excluding the variant base itself), via bam MD-less approach."""
    n = 0
    refpos = read.reference_start
    for op, qlen in read.cigartuples or []:
        if op in (0, 7, 8):
            for q in range(qlen):
                if LO0 <= refpos < HI1:
                    if refpos == pos0:
                        refpos += 1
                        continue
                    b = read.query_sequence[q]
                    if b != read.get_aligned_pairs is None:
                        pass
                refpos += 1
        elif op == 1:
            refpos += 0
        elif op in (2, 3):
            refpos += qlen
    return n


def mismatches_in_window(read):
    """Return list of (refpos, base) of query bases that disagree with reference in window,
    using read.cigarstring + reference via read.get_reference_sequence fallback."""
    out = []
    try:
        refseq = read.get_reference_sequence().upper()
    except Exception:
        refseq = None
    if refseq:
        rp = read.reference_start
        for op, qlen in read.cigartuples or []:
            if op in (0, 7, 8):
                for q in range(qlen):
                    gp = rp  # reference_start-relative coordinate
                    if LO0 <= gp < HI1 and q < len(read.query_sequence):
                        rb = refseq[q] if q < len(refseq) else ""
                        qb = read.query_sequence[q]
                        if rb and qb != rb and qb == ALT:
                            out.append((gp - POS0, qb))
                rp += qlen
            elif op == 1:
                pass
            elif op in (2, 3):
                pass
    return out


def profile(bam, sample):
    alt_reads, ref_reads = [], []
    mate_call = []
    for r in bam.fetch(CHROM, LO0, HI1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        rp = POS0 - r.reference_start  # 0-based offset of variant within read ref span
        if not (0 <= rp < r.reference_end - r.reference_start):
            continue
        # find query index via aligned pairs
        qbase = None
        for gp, qp in r.get_aligned_pairs():
            if gp == POS0:
                if qp is not None:
                    qbase = r.query_sequence[qp]
                    qqual = r.query_qualities[qp]
                break
        if qbase is None:
            continue
        is_alt = qbase == ALT
        extra = {
            "name": r.query_name,
            "strand": "-" if r.is_reverse else "+",
            "call": qbase,
            "qual": int(qqual),
            "mq": r.mapping_quality,
            "mate_start": (r.mate_reference_start if r.mate_reference_start is not None else None),
            "mate_chrom": None if r.mate_reference_id is None else bam.get_reference_name(r.mate_reference_id),
            "mate_pos": POS and (r.mate_reference_start is not None and r.mate_reference_start <= POS0 < (r.next_reference_end or 0)),
            "other_alt_mms": mismatches_in_window(r),
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "read_len": r.query_length,
            "tlen": r.template_length,
        }
        (alt_reads if is_alt else ref_reads).append(extra)
    print(f"=== {sample}: alt_read_count={len(alt_reads)} ===")
    for a in alt_reads:
        print("  ALT:", a)
    print(f"--- {sample}: window noise ---")
    other_calls = {}
    for r in ref_reads:
        other_calls[r["call"]] = other_calls.get(r["call"], 0) + 1
        if r["other_alt_mms"]:
            print("  ref-read alt-mms in window:", r["name"], r["other_alt_mms"])
    print("  ref-read calls:", other_calls)
    # mate check
    names = [a["name"] for a in alt_reads]
    byname = {}
    for r in bam.fetch(CHROM, LO0, HI1):
        if r.query_name in names:
            for gp, qp in r.get_aligned_pairs():
                if gp == POS0:
                    if qp is not None:
                        byname.setdefault(r.query_name, []).append((r.is_secondary, r.is_supplementary, r.is_reverse, r.query_sequence[qp], r.query_qualities[qp]))
                    break
    print(f"--- {sample}: all reads at locus sharing alt-read names ---")
    for n, calls in byname.items():
        print("  ", n, calls)
    return alt_reads, ref_reads


if __name__ == "__main__":
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    at, rt = profile(bt, "TUMOR")
    an, rn = profile(bn, "NORMAL")
    print("=== summary ===")
    print("tumor alts:", len(at), "normal alts:", len(an))