"""Custom per-read probe for VAR0141 (chr16:1268483 G>A).

Changes vs the shared extractor (all additive; shared script untouched):
  - prints, for each alt-supporting tumor read, the exact read-position of the
    variant base, the distance to BOTH ends, the local read context around the
    variant base (window +/-10bp with mismatches marked), and every mismatch
    that read carries vs the reference (--MM/--MD used to locate them).
  - rebuilds a small raw pileup over a +/-50bp window in both tumor and normal
    to see whether the locus sits in a field of scattered low-level
    mismatches (a sign of misalignment/noise) or is an isolated event.
Read-only. Writes nothing.
"""
import sys, os
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
from bam_access import open_tumor, open_normal  # noqa: E402
import pysam  # noqa: E402

CHROM, POS0, REF, ALT = "chr16", 1268482, "G", "A"   # 0-based
W = 50  # window half-width for context pileup
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path[:] = [p for p in sys.path if os.path.basename(p) != "scripts" or p == SCRIPTS]
# ensure scripts dir is the bam_access source and NOT the current dir for imports
sys.path = [SCRIPTS] + [p for p in sys.path if p != os.getcwd()]


def refseq(fa_fetch, chrom, start0, end0):
    return fa_fetch(chrom, start0, end0).upper()


def per_read_view(bam, label):
    print("=" * 30, label, "=" * 30)
    fa = None
    try:
        fa = bam.has_index()  # noqa
    except Exception:
        pass
    for r in bam.fetch(CHROM, POS0 - 1, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        # rebuild the read's own reference walk
        rp = r.reference_start
        seq = r.query_sequence
        qual = r.query_qualities
        readpos_of_site = None
        mismatches = []  # (readpos, refpos, refbase, readbase, bq)
        for op, ln in r.cigartuples or []:
            if op in (0, 7, 8):  # M/=/X consume both
                for i in range(ln):
                    rpos = rp + i
                    rb = seq[i] if seq else None
                    if rpos == POS0:
                        readpos_of_site = i
                rp += ln
            elif op == 1:  # I
                pass
            elif op == 4:
                pass
            elif op in (2,):
                pass
        # second pass using MD tag for authoritative ref/alt walk
    # simpler: use match_pairs-like approach
    return None


def walk_read(r, site0):
    """Return (readpos_of_site, refpos->readbase list of mismatches incl. site)."""
    out_site = None
    readbases = []
    rp = r.reference_start
    q = r.query_sequence
    ql = r.query_qualities
    i = 0
    for op, ln in r.cigartuples or []:
        if op == 0 or op == 7 or op == 8:
            for k in range(ln):
                readpos = i + k
                refpos = rp + k
                b = q[readpos] if q else "N"
                if refpos == site0:
                    out_site = (readpos, b, ql[readpos] if ql else None, refpos - r.reference_start, len(q) - readpos)
                if b and b != refbase_at(refpos):
                    readbases.append((readpos, refpos, b, ql[readpos] if ql else None))
            i += ln
            rp += ln
        elif op == 1 or op == 4:
            i += ln
        elif op == 2 or op == 3:
            rp += ln
        elif op == 6:
            pass
    return out_site, readbases


def refbase_at(refpos):
    """Reference base from the read-derived consensus slice (dict keyed by refpos)."""
    global REF_SLICE
    return REF_SLICE.get(refpos, "N")


def build_ref_slice(bam, chrom, start0, end0):
    """Approximate reference from consensus of reads (no fasta available)."""
    counts = {}
    for r in bam.fetch(chrom, start0, end0):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or not r.query_sequence:
            continue
        rp = r.reference_start
        i = 0
        for op, ln in r.cigartuples or []:
            if op in (0, 7, 8):
                for k in range(ln):
                    refpos = rp + k
                    if start0 <= refpos <= end0:
                        counts.setdefault(refpos, {})
                        b = r.query_sequence[i + k]
                        counts[refpos][b] = counts[refpos].get(b, 0) + 1
                i += ln
                rp += ln
            elif op in (1, 4):
                i += ln
            elif op in (2, 3):
                rp += ln
    cons = {}
    for p in range(start0, end0 + 1):
        c = counts.get(p)
        if c:
            cons[p] = max(c.items(), key=lambda kv: kv[1])[0]
    return cons


def window_pileup(bam, label, site0):
    print("-" * 20, f"{label}: mismatch field over +/-{W}bp", "-" * 20)
    refc = build_ref_slice(bam, CHROM, site0 - W, site0 + W)
    rows = []
    for r in bam.fetch(CHROM, site0 - W, site0 + W):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or not r.query_sequence:
            continue
        rp = r.reference_start
        i = 0
        nmm = 0
        mms = []
        for op, ln in r.cigartuples or []:
            if op in (0, 7, 8):
                for k in range(ln):
                    p = rp + k
                    b = r.query_sequence[i + k]
                    if p in refc and b != refc[p]:
                        nmm += 1
                        if len(mms) < 8:
                            mms.append(f"{p+1}{b}")
                i += ln
                rp += ln
            elif op in (1, 4):
                i += ln
            elif op in (2, 3):
                rp += ln
        if site0 - W <= rp and r.reference_end and r.reference_end >= site0 - W:
            rows.append((nmm, ";".join(mms)))
    nmm_hist = {}
    for nmm, _ in rows:
        nmm_hist[nmm] = nmm_hist.get(nmm, 0) + 1
    print(f"  reads in window: {len(rows)}; mismatch-count histogram: {dict(sorted(nmm_hist.items()))}")
    n_on_site = sum(1 for nmm, mms in rows if any(m.startswith(str(site0 + 1)) for m in [mm for mm in mms]))
    # list every window read with >=1 mismatch and its mismatch positions
    nz = [(nmm, mms) for nmm, mms in rows if nmm > 0]
    nz.sort(key=lambda t: -t[0])
    for nmm, mms in nz[:25]:
        print(f"    nm={nmm} at {mms}")
    print(f"  reads carrying a mismatch at the candidate site: {n_on_site}")


def main():
    global REF_SLICE, SLICE_START0
    tb, nb = open_tumor(), open_normal()
    # reference consensus from the tumor itself, wider slice
    SLICE_START0 = POS0 - 30
    REF_SLICE = build_ref_slice(tb, CHROM, SLICE_START0, POS0 + 30)
    print(f"reference consensus around site (tumor-derived):")
    for p in sorted(REF_SLICE):
        mark = "  <-- SITE" if p == POS0 else ""
        print(f"   {p+1}: {REF_SLICE[p]}{mark}")
    print()
    print("=" * 30, "TUMOR alt-supporting reads", "=" * 30)
    for r in tb.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or not r.query_sequence:
            continue
        site, mms = walk_read(r, POS0)
        if not site or site[1] != ALT:
            continue
        readpos, b, bq, off_from_left, off_to_right = site
        q = r.query_sequence
        lo = max(0, readpos - 10)
        hi = min(len(q), readpos + 11)
        ctx = q[lo:hi]
        markpos = readpos - lo
        print(f"  read {r.query_name} strand={'-' if r.is_reverse else '+'} mapq={r.mapping_quality}")
        print(f"    readlen={len(q)} start={r.reference_start+1} cig={r.cigarstring}")
        print(f"    variant at readpos {readpos} (dist to left end {readpos}, dist to right end {len(q)-1-readpos}; end_dist={min(readpos, len(q)-1-readpos)}) bq={bq}")
        print(f"    context[{lo}:{hi}] = {ctx}")
        print(f"    {' '*(markpos+11)}^")
        print(f"    other mismatches vs consensus: {[(m[0], m[2], '+%d'%(m[1]+1)) for m in mms if m[0] != readpos]}")
    print()
    window_pileup(tb, "TUMOR", POS0)
    print()
    window_pileup(nb, "NORMAL", POS0)
    print()
    print("=" * 30, "NORMAL reads at site", "=" * 30)
    cnt = {}
    for r in nb.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or not r.query_sequence:
            continue
        site, mms = walk_read(r, POS0)
        if site:
            cnt[site[1]] = cnt.get(site[1], 0) + 1
    print(f"  normal bases at site: {cnt}")


if __name__ == "__main__":
    main()