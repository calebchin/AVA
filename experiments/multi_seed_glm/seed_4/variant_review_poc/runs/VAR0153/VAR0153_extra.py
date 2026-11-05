"""Additional read-level checks for VAR0153 chr4:69221313 C>G.
Written by the VAR0153 adjudicator; run with the workspace venv python.
Adds: local mismatch context around the locus on alt vs ref reads,
indel presence near locus, fragment pairing, and a binomial test for
the normal's 0/61 alt count.
"""
import sys, math
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 69221313  # 1-based
REF, ALT = "C", "G"
W = 25  # window around locus

def reads_at(bam, chrom="chr4"):
    for r in bam.fetch("chr4", POS - 130, POS + 130):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        yield r

def mismatches_in_window(r):
    """dict offsets -> base for mismatches within +-W of POS (reference-relative)."""
    mm = []
    a = r.get_aligned_pairs(with_seq=True)
    for qpos, rpos, base in a:
        if rpos is None or base is None:
            continue
        d = rpos + 1 - POS  # rpos is 0-based
        if -W <= d <= W:
            refb = base.upper()
            qb = r.query_sequence[qpos].upper() if qpos is not None else None
            if qb is None:
                continue
            if qb != refb:
                mm.append((d, refb, qb))
    return mm

def indel_near(r):
    return any(op in (1, 2) for op, ln in r.cigartuples or []) and any(
        abs((p or 0) + 1 - POS) <= W for q, p, b in r.get_aligned_pairs(with_seq=True)
        if b is None and q is None)

def summarize(bamfile, name, f):
    bam = f()
    alt_mm_window = []
    ref_mm_window = []
    indels_alt = 0
    indels_ref = 0
    alts = []
    refs = 0
    for r in reads_at(bam):
        seq = r.query_sequence
        base_at_pos = None
        for q, p, b in r.get_aligned_pairs(with_seq=True):
            if p is not None and p + 1 == POS and q is not None:
                base_at_pos = seq[q].upper()
        if base_at_pos is None:
            continue
        mm = mismatches_in_window(r)
        is_alt = base_at_pos == ALT
        if is_alt:
            alts.append(r)
            alt_mm_window.extend(mm)
            if getattr(r, "_hasindel", False) or any(o != 0 for o, l in (r.cigartuples or [])):
                indels_alt += 1
        elif base_at_pos == REF:
            refs += 1
            ref_mm_window.extend(m for m in mm if m[0] != 0)
            if any(o != 0 for o, l in (r.cigartuples or [])):
                indels_ref += 1
    # mismatch context: exclude the variant itself at d==0
    from collections import Counter
    alt_by_d = Counter(abs(d) for d, rb, qb in alt_mm_window if d != 0)
    ref_by_d = Counter(abs(d) for d, rb, qb in ref_mm_window)
    print(f"== {name} ==")
    print(f"alt reads: {len(alts)}, ref reads counted: {refs}")
    print(f"alt reads w/ any cigar indel: {indels_alt}; ref w/ indel: {indels_ref}")
    print(f"alt reads: other mismatch positions nearby (|d|,count): {sorted(alt_by_d.items())}")
    print(f"ref reads: mismatch positions nearby over {refs} reads: {sorted(ref_by_d.items())[:12]}")
    # fragment pairing among alt reads
    starts = [r.reference_start for r in alts]
    mates = [(r.next_reference_start, r.is_read1) for r in alts]
    print("alt read starts:", sorted(starts))
    # binomial P(0 alt reads | depth 61, sample from Binom(61, vaf_true)) given tumor vaf ~0.123
    n, p = 61, 0.123
    p0 = (1 - p) ** n
    p_het = (1 - 0.5) ** n  # germline het: expect ~30 alt reads
    print(f"P(normal 0/61 alt | true vaf=0.123) = {p0:.3g}")
    print(f"P(normal 0/61 alt | germline het vaf=0.5) = {p_het:.3g}")
    bam.close()

summarize(open_tumor(), "TUMOR", open_tumor)
summarize(open_normal(), "NORMAL", open_normal)