#!/usr/bin/env python -I
"""Custom derived view for VAR0042 (uses only bam_access helper + alignment files).

Adds: ref-read NM distribution, per-read mismatch position patterns for alt vs
ref reads, indel/nearby-mismatch context, and read-length info.
"""
import json, os, sys, statistics as st
from collections import Counter

VAR_DIR = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import pysam
import bam_access

CHROM, POS1 = "chr8", 134551401   # 1-based
POS0 = POS1 - 1
REF, ALT = "G", "A"
FLANK = 30   # bp around the locus to profile mismatches in

def fetch_reads(bam):
    out = []
    for aln in bam.fetch(CHROM, POS0 - 2, POS0 + 2):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        if aln.query_sequence is None:
            continue
        out.append(aln)
    return out

def aln_pairs(aln):
    """Yield (ref_pos, query_pos) for aligned match/mismatch blocks."""
    if aln.cigartuples is None:
        return
    refp = aln.reference_start
    qp = 0
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):
            for k in range(l):
                yield refp + k, qp + k
            refp += l; qp += l
        elif op == 1:
            qp += l
        elif op == 2 or op == 3:
            refp += l
        # 4 softclip: q stays; nothing
        else:
            break

def mm_positions(aln, region_lo, region_hi):
    """List of (ref_pos, ref_base, read_base) mismatches within [lo,hi) 0-based."""
    out = []
    seq = aln.query_sequence
    mms = []
    try:
        for r, q, b in aln.get_aligned_pairs(matches_only=True, with_seq=True):
            mms = None
            # with_seq gives uppercase ref base; b is read base
            if b is None or r is None:
                continue
            if region_lo <= r < region_hi and b.upper() != b.upper() and False:
                pass
            if region_lo <= r < region_hi:
                readb = seq[q].upper() if q is not None else None
                refb = b.upper()
                if readb and readb != refb and refb not in "N" and readb != "N":
                    out.append((r, refb, readb))
    except ValueError:
        pass
    return out

def profile(bam, label):
    reads = fetch_reads(bam)
    at_site = []
    nms = []
    alt_reads = []
    ref_reads = []
    for aln in reads:
        # find query pos at locus
        qpos = None
        refb = None
        for r, q in aln_pairs(aln):
            if r == POS0:
                qpos = q
                break
        if qpos is None:
            continue
        seq = aln.query_sequence
        base = seq[qpos].upper()
        # reference base at locus as reported: use md? trust REF given
        qual = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        qlen = aln.query_length or len(seq)
        end_dist = min(qpos, qlen - 1 - qpos)
        rec = dict(base=base, qual=qual, mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                   nm=nm, end_dist=end_dist, start=int(aln.reference_start), readlen=qlen)
        at_site.append(rec)
        if nm is not None:
            nms.append(nm)
        # mismatches in +-FLANK window
        lo, hi = POS0 - FLANK, POS0 + FLANK
        mms = []
        seq_u = seq.upper()
        for r, q in aln_pairs(aln):
            if lo <= r < hi:
                if q is None:
                    continue
                readb = seq_u[q]
                # ref base: N on unknown; we use locus-level check only if read base != given ref
                # We don't have ref sequence; use MD tag for truth if present
                mms.append((r, readb))
        # compute mismatches in window using MD tag
        mdmms = []
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        rec["window_mm"] = None
        if md is not None:
            # parse MD
            mism = []
            i = 0; rp = aln.reference_start; num = ""
            for ch in md:
                if ch.isdigit():
                    num += ch
                else:
                    if num:
                        rp += int(num); num = ""
                    if ch == "^":
                        # deletion; consume subsequent letters
                        i_del = ""
                        dels = ""
                        j = md.index(ch) + 1
                        while j < len(md) and md[j].isalpha():
                            dels += md[j]; j += 1
                        rp += len(dels)
                        break_iter = True
            # simpler: use get_aligned_pairs with seq comparison via MD properly below
        # Simplest robust approach: rebuild mismatches from aligned pairs vs pileup ref? skip here
        rec["has_md"] = md is not None
        if base == ALT:
            alt_reads.append(rec)
        elif base == REF:
            ref_reads.append(rec)
        else:
            ref_reads.append(rec)  # count in NM distribution
    other = [r for r in at_site if r["base"] not in (REF, ALT)]
    return dict(label=label, at_site=len(at_site), n_ref=len(ref_reads), n_alt=len(alt_reads),
                other=[(r["base"], ) for r in other],
                ref_nm_hist=Counter(r["nm"] for r in ref_reads if r["nm"] is not None),
                alt_nm_hist=Counter(r["nm"] for r in alt_reads if r["nm"] is not None),
                ref_readlen=Counter(r["readlen"] for r in ref_reads),
                alt_readlen=Counter(r["readlen"] for r in alt_reads),
                alt_enddists=[r["end_dist"] for r in alt_reads],
                alt_qual_median=st.median([r["qual"] for r in alt_reads]) if alt_reads else None)

def main():
    bt = bam_access.open_tumor()
    t = profile(bt, "tumor")
    bt.close()
    bn = bam_access.open_normal()
    n = profile(bn, "normal")
    bn.close()
    out = dict(chrom=CHROM, pos=POS1, ref=REF, alt=ALT, tumor=t, normal=n)
    def mismatches_window(bam, base_filter, lo, hi, limit=60):
        rows = []
        for aln in fetch_reads(bam):
            seq = aln.query_sequence.upper()
            qpos = None
            for r, q in aln_pairs(aln):
                if r == POS0:
                    qpos = q
                    break
            if qpos is None:
                continue
            if seq[qpos] != base_filter:
                continue
            mms = []
            try:
                for r, q, b in aln.get_aligned_pairs(matches_only=True, with_seq=True):
                    if r is None or q is None:
                        continue
                    if lo <= r < hi and seq[q].upper() != "N" and b is not None and "N" not in b.upper() and seq[q].upper() != b.upper():
                        mms.append((r - POS0, b.upper(), seq[q].upper()))
            except ValueError:
                continue
            rows.append(dict(base=seq[qpos], mms=mms))
            if len(rows) >= limit:
                break
        return rows
    lo, hi = POS0 - 30, POS0 + 30
    bt1 = bam_access.open_tumor()
    out["tumor_alt_mm_window"] = mismatches_window(bt1, ALT, lo, hi)
    bt1.close()
    bt2 = bam_access.open_tumor()
    out["tumor_ref_mm_window"] = mismatches_window(bt2, REF, lo, hi, limit=60)
    bt2.close()
    bn2 = bam_access.open_normal()
    out["normal_mm_window"] = mismatches_window(bn2, REF, lo, hi, limit=40)
    bn2.close()
    with open(os.path.join(VAR_DIR, "custom_view.json"), "w") as fh:
        json.dump(dict(chrom=CHROM, pos=POS1, ref=REF, alt=ALT, tumor_profile=t,
                       normal_profile=n, alt_mm_window=out.get("tumor_alt_mm_window"),
                       ref_mm_window=out.get("tumor_ref_mm_window"),
                       normal_mm_window=out.get("normal_mm_window")), fh, indent=2)
    # console summary
    print("TUMOR", json.dumps(t, default=lambda c: dict(c)))
    print("NORMAL", json.dumps(n, default=lambda c: dict(c)))

if __name__ == "__main__":
    main()