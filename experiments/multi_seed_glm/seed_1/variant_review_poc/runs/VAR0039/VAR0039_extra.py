"""Supplemental read-level checks for VAR0039 (modified copy logic; shares bam_access).
Adds: pair/fragment cloning check for alt reads, mismatch profile over +/-15bp window
(alt vs ref reads), and low-BQ-tolerance alt scan of normal depth.
"""
import json, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr4", 46574681, "G", "A"
POS0 = POS - 1
W = 15  # window bp each side

def fetch_primary(bam, p0, p1):
    out = []
    for r in bam.fetch(CHROM, p0, p1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            continue
        out.append(r)
    return out

def mismatch_profile(bam):
    """For each primary read overlapping POS0, count mismatches vs reference within
    the +/-15bp window (simple per-base compare using cigar M blocks)."""
    p0, p1 = POS0 - W, POS0 + W + 1
    reads = fetch_primary(bam, p0, p1)
    ref = bam.get_reference_sequence().upper() if hasattr(bam, "get_reference_sequence") else None
    rows = []
    for r in reads:
        if r.query_sequence is None:
            continue
        mm, mm_not_alt = 0, 0
        for (qp, rp, base, bq) in r.get_aligned_pairs(matches_only=True, with_seq=True):
            if not (p0 <= rp < p1):
                continue
            q = r.query_sequence[qp].upper()
            refb = (base.upper() if base is not None else "N")
            if q != refb:
                mm += 1
                if not (rp == POS0 and q == ALT):
                    mm_not_alt += 1
        rows.append(dict(has_alt=(r.query_sequence[
            [pr.query_position for pr in [0]] and 0] if False else None)))
    # simpler: recompute per read with query base at variant
    prof = []
    for r in reads:
        var_qp = r.get_aligned_pairs(matches_only=False)
        var_pos = None
        for qp, rp in var_pos_pairs(var_pos_pairs(r)):
            pass
    return reads, rows

def var_pos_pairs(r):
    return [(qp, rp) for (qp, rp) in r.get_aligned_pairs(matches_only=False)
            if rp == POS0 and qp is not None]

def main():
    bt, bn = bam_access.open_tumor(), bam_access.open_normal()
    p0, p1 = POS0 - W, POS0 + W + 1
    ref_reads, alt_reads = [], []
    extra = {}
    for name, bam in (("tumor", bt), ("normal", bn)):
        alt_r, ref_r = [], []
        for r in fetch_primary(bam, p0, p1):
            qp = None
            for (q, rp) in r.get_aligned_pairs(matches_only=False):
                if rp == POS0:
                    if q is None:
                        qp = "del"
                    else:
                        qp = q
                    break
            if qp is None or qp == "del":
                continue
            base = r.query_sequence[qp].upper()
            bq = int(r.query_qualities[qp]) if r.query_qualities else None
            rec = dict(base=base, bq=bq, mapq=int(r.mapping_quality),
                       start=int(r.reference_start),
                       mate_start=(r.next_reference_start if r.next_reference_start is not None else -1),
                       is_rev=bool(r.is_reverse), read1=bool(r.is_read1), read2=bool(r.is_read2))
            if base == ALT:
                alt_r.append(rec)
            elif base == REF:
                ref_r.append(rec)
        n_alt = len(alt_r)
        # fragment cloning: alt reads sharing the same (start, mate_start, read1/2) combo
        combos = {}
        for a in alt_r:
            k = (a["start"], a["mate_start"], a["is_rev"])
            combos[k] = combos.get(k, 0) + 1
        max_combo = max(combos.values()) if combos else 0
        # alt-read start spread vs ref-read start spread (stack detection)
        sds = sorted({a["start"] for a in alt_r})
        sdr = sorted({a["start"] for a in ref_r})
        # window mismatch counts, alt vs ref reads (tumor only)
        mm_by_group = {"alt": [], "ref": []}
        if name == "tumor":
            for r in fetch_primary(bt, p0, p1):
                groups = {"alt": [(q, rp) for (q, rp) in r.get_aligned_pairs(matches_only=False) if rp == POS0 and q is not None], "ref": []}
                vp = groups["alt"]
                qp = vp[0][0] if vp and vp[0][1] == POS0 else None
                if qp is None:
                    continue
                base = r.query_sequence[qp].upper()
                g = "alt" if base == ALT else ("ref" if base == REF else None)
                if g is None:
                    continue
                mm = 0
                for (q, rp, seq) in r.get_aligned_pairs(matches_only=True, with_seq=True):
                    if seq is None or not (p0 <= rp < p1):
                        continue
                    if r.query_sequence[q].upper() != seq.upper():
                        mm += 1
                mm_by_group[g].append(mm)
        extra[name] = dict(
            alt_count=n_alt, ref_count=len(ref_r),
            alt_start_min=min(sds) if sds else None,
            alt_start_max=max(sds) if sds else None,
            alt_start_span=(sds[-1] - sds[0]) if len(sds) > 1 else 0,
            ref_start_span=(sdr[-1] - sdr[0]) if len(sdr) > 1 else 0,
            alt_max_reads_per_start_mate_combo=max_combo,
            alt_all_combo_distinct=(max_combo == 1 if combos else None),
            window_mm_median_alt=(st.median(mm_by_group["alt"]) if mm_by_group["alt"] else None),
            window_mm_median_ref=(st.median(mm_by_group["ref"]) if mm_by_group["ref"] else None),
            window_mm_max_alt=(max(mm_by_group["alt"]) if mm_by_group["alt"] else None),
            window_mm_max_ref=(max(mm_by_group["ref"]) if mm_by_group["ref"] else None),
            alt_read_details=alt_r[:30],
        )
    print(json.dumps(extra, indent=1))

if __name__ == "__main__":
    main()