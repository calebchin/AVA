#!/usr/bin/env python
"""Custom derived features for VAR0304 (my working copy; reads alignments only).

Runs -I-safe: adds the scripts dir explicitly, opens alignments via bam_access.
Computes, per sample:
  - alt-read mismatch geometry: which read end the variant sits near (5'/3'),
    full list of mismatches along each alt read (positions + ref-consensus base)
  - ref-read NM baseline
  - local reference context (+/-12bp consensus from ref reads) around the locus
  - nearby-window extra alt/mismatch signal (positions where the alt reads'
    query disagrees with ref consensus within +/-50bp)
"""
import sys, os, json, statistics as st
import pysam

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
if SCRIPTS not in sys.path:
    sys.path.insert(0, SCRIPTS)
import bam_access  # noqa: E402

CHROM = "chr18"
POS = 54239111  # 1-based
REF, ALT = "C", "T"
FLANK = 12       # context half-width from ref-read consensus
WIN = 50         # nearby window to look for additional disagreement


def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect(bam):
    """Return list of dicts with per-read info at the locus plus the alignment."""
    pos0 = POS - 1
    out = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(aln=aln, qpos=qpos, base=None, bq=None)
            if qpos is not None and aln.query_sequence is not None:
                rec["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    rec["bq"] = int(aln.query_qualities[qpos])
            out.append(rec)
    return out


def primary(rec):
    a = rec["aln"]
    return not (a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail)


def read_span(a):
    """(ref_start0, ref_end0) of aligned block."""
    return int(a.reference_start), int(a.reference_end or a.reference_start)


def ref_consensus(recs, s0, s1):
    """Simple majority consensus of primary ref-carrier reads over ref span [s0,s1)."""
    counts = {}
    for rec in recs:
        a, q = rec["aln"], rec["aln"].query_sequence
        if not primary(rec) or a.reference_end is None:
            continue
        # get_aligned_pairs yields (query_pos, ref_pos) with matches_only=True
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if s0 <= rp < s1 and qp is not None:
                counts.setdefault(rp, {}).setdefault(q[qp].upper(), 0)
                counts[rp][q[qp].upper()] += 1
    cons = {}
    for rp, c in counts.items():
        tot = sum(c.values())
        if tot >= 5:
            cons[rp] = max(c.items(), key=lambda kv: kv[1])[0]
    return cons


def mismatch_profile(a, cons):
    """Mismatches of read a against consensus inside its aligned block."""
    qs = a.query_sequence
    out = []
    if a.reference_end is None:
        return out
    for qp, rp in a.get_aligned_pairs(matches_only=True):
        if rp not in cons or qp is None:
            continue
        b = qs[qp].upper()
        if b != cons[rp]:
            out.append(dict(rp=rp, base=b, ref_cons=cons[rp],
                            from_site=rp - (POS - 1)))
    return out


def analyze_sample(bam, tag):
    recs = collect(bam)
    prim = [r for r in recs if primary(r) and r["base"] is not None]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    pos0 = POS - 1
    s_lo, s_hi = pos0 - FLANK, pos0 + FLANK + 1
    cons = ref_consensus(recs, s_lo - WIN, s_hi + WIN)
    ctx = "".join(cons.get(p, "?") for p in range(s_lo, s_hi))
    ref_nm = []
    for r in ref_r:
        try:
            ref_nm.append(int(r["aln"].get_tag("NM")))
        except KeyError:
            pass
    alt_rows = []
    for rec in alt_r:
        a = rec["aln"]
        qpos = rec["qpos"]
        qlen = len(a.query_sequence) if a.query_sequence else None
        dist_l, dist_r = qpos, qlen - 1 - qpos
        try:
            nm = int(a.get_tag("NM"))
        except KeyError:
            nm = None
        mm = mismatch_profile(a, cons)
        alt_rows.append(dict(
            strand="-" if a.is_reverse else "+",
            bq=rec["bq"], mapq=int(a.mapping_quality),
            qlen=qlen, dist_to_left_end=dist_l, dist_to_right_end=dist_r,
            nm=nm,
            is_read1=not a.is_read2, mate_rev=a.mate_is_reverse,
            ref_start=int(a.reference_start),
            extra_mismatches=mm,
        ))
    # window scan: any non-(ref) consensus-disagreement at nearby positions among
    # reads that are NOT our alt reads (context of stray damage), and per-position
    # counts of ALT base across all primary reads +/- WIN bp
    win_counts = {}
    scan_lo, scan_hi = pos0 - WIN, pos0 + WIN + 1
    for rec in recs:
        a = rec["aln"]
        if not primary(rec) or a.reference_end is None:
            continue
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if scan_lo <= rp < scan_hi and rp != pos0 and qp is not None:
                b = a.query_sequence[qp].upper()
                win_counts.setdefault(rp, {}).setdefault(b, 0)
                win_counts[rp][b] += 1
    nearby_alt = {rp: c.get(ALT, 0) for rp, c in win_counts.items() if c.get(ALT, 0) > 0}
    nearby_other = {rp: {b: c for b, c in d.items() if b != cons.get(rp)}
                    for rp, d in win_counts.items()}
    return dict(
        sample=tag,
        context_plus_minus12=context_str(ctx, cons),
        context_site=cons.get(pos0, "?"),
        ref_nm=dict(n=len(ref_nm), median=(st.median(ref_nm) if ref_nm else None),
                    max=(max(ref_nm) if ref_nm else None),
                    mean=(round(st.mean(ref_nm), 3) if ref_nm else None)),
        alt_read_detail=alt_rows,
        nearby_alt_positions={str(rp + 1): c for rp, c in sorted(nearby_alt.items())
                              if rp + 1 != POS},
        nearby_alt_total_excl_site=sum(nearby_alt.values()),
        nearby_all_mismatch_total_excl_site=sum(
            sum(d.values()) for d in nearby_other.values()),
    )


def context_str(ctx, cons):
    # mark the site (middle)
    return ctx


def main():
    out_path = sys.argv[1] if len(sys.argv) > 1 else "evidence_extra.json"
    bt = bam_access.open_tumor()
    t = analyze_sample(bt, "tumor"); bt.close()
    bn = bam_access.open_normal()
    n = analyze_sample(bn, "normal"); bn.close()
    rep = dict(locus=f"{CHROM}:{POS}", change=f"{REF}>{ALT}")
    rep["tumor"] = t
    rep["normal"] = n
    with open(out_path, "w") as fh:
        json.dump(rep, fh, indent=2)
    print(json.dumps({k: v for k, v in t.items() if k != "alt_read_detail"}, indent=1))
    print(json.dumps({k: v for k, v in n.items() if k != "alt_read_detail"}, indent=1))
    print("TUMOR alt rows:")
    for r in t["alt_read_detail"]:
        print(" ", r)
    print("NORMAL alt rows:")
    for r in n["alt_read_detail"]:
        print(" ", r)


if __name__ == "__main__":
    main()