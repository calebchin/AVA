"""Custom per-read check for VAR0211 chr3:131680246 A>T.

Adds to the stock extractor:
  - distinct QNAMEs (true fragment identity, not just start position) among alt reads
  - whether mates of alt reads also cover the site (overlapping-mate/PCR-stacking check)
  - NM distribution of REF reads (baseline vs alt-read NM)
  - per-read alt context: is the alt base part of any local misalignment (CIGAR within 10bp)
Only touches BAM data at this locus via bam_access.
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr3", 131680246, "A", "T"  # 1-based
zero = POS - 1


def fetch_af(handle):
    return [r for r in handle.fetch(CHROM, zero, POS + 1)
            if not r.is_unmapped and not r.is_secondary and not r.is_supplementary
            and not r.is_duplicate]


def cigar_has_indel_near(read, pos0, window=10):
    """True if an indel CIGAR op overlaps [pos0-window, pos0+window]."""
    p = read.reference_start
    for op, ln in read.cigartuples or []:
        if op in (4, 5):   # soft/hard clip: not reference-consuming
            continue
        op_start, op_end = p, p + ln
        if op in (1, 2, 3):  # I/D/N reference ops
            if op_start - window <= pos0 <= op_end + window:
                return op, ln
        p = op_end
    return None


def base_at(read, refpos0):
    """True query base/BQ at a reference position, CIGAR-correct, via aligned pairs.
    Returns (base, bq, indel_at_site) where indel_at_site is I/D if this position
    falls inside an insertion/deletion CIGAR op."""
    pairs = read.get_aligned_pairs(matches_only=False)
    for qp, rp in pairs:
        if rp == refpos0:
            if qp is None:
                return ("DEL", None, "D")
            return (read.query_sequence[qp].upper(), read.query_qualities[qp], None)
    # position not directly covered: check if inside an insertion
    prev = None
    for op, ln in read.cigartuples or []:
        pass
    # fall back: scan cigar to see if refpos0 is skipped by an insertion op
    p = read.reference_start
    for op, ln in read.cigartuples or []:
        if op == 1:  # insertion consumes no reference
            if p <= refpos0 <= p + 1:
                return ("I", None, "I")
        if op != 1:
            p += ln
    return (None, None, None)


def detail(sample_name, af):
    ref_nms, alt_reads, other = [], [], []
    del_at_site = 0
    for r in af:
        if r.reference_start <= zero < r.reference_end:
            base, bq, ind = base_at(r, zero)
            if base == "DEL":
                del_at_site += 1
            elif base == ALT:
                alt_reads.append(r)
            elif base == REF:
                ref_nms.append(r.get_tag("NM") if r.has_tag("NM") else None)
            elif base is not None:
                other.append((r.query_name, base))
    print(f"== {sample_name}: total covering primary={len(af)} ref={len(ref_nms)} alt={len(alt_reads)} "
          f"del_at_site={del_at_site} other={other}")
    import statistics as st
    if ref_nms:
        print(f"   REF NM: median={st.median(ref_nms)} mean={sum(ref_nms)/len(ref_nms):.2f} max={max(ref_nms)} "
              f"frac>=2: {sum(1 for n in ref_nms if n>=2)/len(ref_nms):.2f}")
    frag_names = [r.query_name for r in alt_reads]
    print(f"   ALT distinct QNAMEs: {len(set(frag_names))}/{len(frag_names)} -> {sorted(set(frag_names))}")
    print(f"   ALT distinct ref_start: {sorted(set(r.reference_start for r in alt_reads))}")
    print(f"   ALT distinct mate positions: {sorted(set((r.next_reference_name, r.next_reference_start) for r in alt_reads))}")
    for r in sorted(alt_reads, key=lambda x: x.reference_start):
        base, bq, ind = base_at(r, zero)
        indel = cigar_has_indel_near(r, zero)
        # where exactly is the indel op relative to the site?
        p, ind_detail = r.reference_start, None
        for op, ln in r.cigartuples or []:
            if op in (1, 2) and abs(p - zero) <= 10:
                ind_detail = ("I" if op == 1 else "D", ln, p - zero)
            if op != 1:
                p += ln
        print(f"   ALT {r.query_name} start={r.reference_start+1} strand={'-' if r.is_reverse else '+'} "
              f"len={r.infer_query_length()} q_end_dist={r.reference_end - 1 - zero} base={base} bq={bq} "
              f"mapq={r.mapping_quality} NM={r.get_tag('NM') if r.has_tag('NM') else 'NA'} "
              f"indel_within_10bp={indel} nearest_indel(offset,op,len)={ind_detail} "
              f"mate={r.next_reference_name}:{r.next_reference_start+1} proper={r.is_proper_pair}")
    # context bases around the alt in alt ref-mate reads (error neighborhood?)


af_t = fetch_af(open_tumor())
af_n = fetch_af(open_normal())
detail("TUMOR", af_t)
detail("NORMAL", af_n)