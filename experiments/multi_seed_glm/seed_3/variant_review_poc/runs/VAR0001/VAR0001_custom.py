"""Custom read-level check for VAR0001 chr2:37379311 A>G.
Added views beyond the shared extractor:
  1. Mismatch context: for each tumor alt read, list ALL mismatched read positions
     in a +/-60bp window around the locus (correlated mismatch clusters = misalignment).
  2. Fragment-level view: queryname of alt reads (are some mates of the same fragment?).
  3. Alt support by mate overlap: if a fragment's TWO mates both cover the locus and
     both show G, that fragment is double-counted independent support.
  4. Normal: any read in the window with the G allele or adjacent mismatches.
  5. Reference base confirmation at the locus.
Run with -I from the scripts dir on sys.path via bam_access import path manipulation.
"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS = "chr2", 37379311  # 1-based
REF, ALT = "A", "G"
Z = POS - 1                    # 0-based
W = 60

def pileup_counts(bam):
    cols = {}
    for col in bam.pileup(contig=CHROM, start=Z - W, stop=Z + W, stepper="nofilter", min_baseq=0, min_mq=0):
        c = collections.Counter()
        pups = col.pileups() if callable(getattr(col, "pileups", None)) else col.pileups
        for r in pups:
            if r.is_refskip or r.is_del:
                c["<del/skip>"] += 1
                continue
            q = r.alignment.query_sequence
            if q is None:
                continue
            b = q[r.query_position]
            c[b] += 1
        cols[col.reference_pos] = c
    return cols

with open_tumor() as tb:
    print("=== TUMOR reads overlapping locus (window +/-60bp) ===")
    cols = pileup_counts(tb)
    v = cols.get(Z, {})
    print(f"0-based pos {Z} pileup: {dict(v)}")
    # window top mismatches vs reference base
    # fetch reads to look at per-read mismatch positions
    reads = list(tb.fetch(contig=CHROM, start=Z - 150, end=Z + 150))
    alts, refs = [], []
    for a in reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        if a.mapping_quality == 0 or a.query_sequence is None:
            continue
        seq, qual = a.query_sequence, a.query_qualities
        # find mismatches vs reference using aligned pairs with_seq
        pairs = a.get_aligned_pairs(matches_only=True, with_seq=True)
        mism = []
        for p3 in pairs:
            qp, rp = p3[0], p3[1]
            s = p3[2] if len(p3) > 2 else None
            if rp is not None and Z - W <= rp <= Z + W and s and seq[qp].upper() != s.upper():
                mism.append((rp, qp, s))
        # does this read cover the locus and with which base?
        base_here, bq_here = None, None
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == Z:
                base_here = seq[qp]
                bq_here = qual[qp]
        info = {"name": a.query_name, "strand": "+" if a.is_forward else "-", "mq": a.mapping_quality,
                "base": base_here, "bq": bq_here, "nm": a.get_tag("NM") if a.has_tag("NM") else None,
                "start": a.reference_start, "flag": a.flag,
                "mism_window": [(rp, s.upper() + ">" + seq[qp].upper()) for rp, qp, s in mism]}
        if base_here == ALT:
            alts.append(info)
        elif base_here == REF:
            refs.append(info)
        print(f"  {a.query_name} {'+' if a.is_forward else '-'} mq={a.mapping_quality} base={base_here} bq={bq_here} "
              f"nm={info['nm']} start={a.reference_start} flag={a.flag} mism={info['mism_window']}")

    print(f"\nalt reads: {len(alts)}, ref reads (window, locus-covering): {len(refs)}")
    # fragment mates: count distinct query_names among alt reads
    names = [i["name"] for i in alts]
    print("alt query_names:", names, " distinct:", len(set(names)))
    for i in alts:
        mate = tb.mate(i["_align"]) if False else None
    # mate-overlap check: for each alt read, fetch its mate and check mate base at locus
    print("\n=== mate check of alt reads ===")
    seen = set()
    for a in reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        if not (a.reference_start <= Z < a.reference_end or 0) and Z not in range(a.reference_start, a.reference_end):
            continue
        # recompute base at locus only for locus-covering reads
    for i in alts:
        for a in reads:
            if a.query_name == i["name"]:
                pass
    # simpler: re-fetch and for each alt-base read, open mate
    for a in tb.fetch(contig=CHROM, start=Z - 150, end=Z + 150):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.query_sequence is None:
            continue
        qp_base = None
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == Z:
                qp_base = a.query_sequence[qp]
        if qp_base == ALT and a.next_reference_name == CHROM:
            try:
                m = tb.mate(a)
            except ValueError:
                print(f"  {a.query_name}: mate unavailable")
                continue
            mbase = None
            if m.query_sequence and m.reference_start is not None:
                for qp, rp in m.get_aligned_pairs(matches_only=True):
                    if rp == Z:
                        mbase = m.query_sequence[qp]
            cov = (m.reference_start <= Z < (m.reference_end or 0)) if m.query_sequence else False
            print(f"  alt-read {a.query_name} ({'+' if a.is_forward else '-'}): mate covers={cov} mate_base={mbase}")

with open_normal() as nb:
    print("\n=== NORMAL: locus pileup ===")
    cols = pileup_counts(nb)
    print(f"0-based pos {Z} pileup: {dict(cols.get(Z, {}))}")
    # any near-G support in window
    gcols = {p: c.get("G", 0) for p, c in cols.items() if c.get("G", 0) > 0}
    print("positions in window with any G:", {p0 + 1: n for p0, n in sorted(gcols.items()) if abs(p0 - Z) <= 12})