#!/usr/bin/env python
"""Supplementary read-level views for VAR0251 (my own copy, run locally, no verdict).

Views added beyond the shared extractor:
  A. ref-read end-distance distribution and read lengths (is alt end-clustering unusual?)
  B. full mismatch map of each alt read (what else does each alt read disagree with?)
  C. mate-pair info for alt reads (mate coordinate, mate strand, insert size)
  D. +-15bp window pileup in tumor and normal: any other mismatches/indel clustering?
"""
import os, sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr9", 61533648, "T", "G"
POS0 = POS1 - 1
FLANK = 15

def readlen(a):
    return a.query_length or (len(a.query_sequence) if a.query_sequence is not None else None)

def qp_at(a, pos0):
    for col in a.get_aligned_pairs(matches_only=False):
        if col[0] == pos0:
            return col[1]
    return None

def window_pileup(bam, lo0, hi0):
    out = {}
    for col in bam.pileup(CHROM, lo0, hi0, truncate=False, stepper="nofilter",
                          min_base_quality=0, max_depth=100000):
        if col.reference_pos < lo0 or col.reference_pos >= hi0:
            continue
        c = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                c["DEL/SKIP"] += 1
                continue
            c[aln.query_sequence[pr.query_position].upper()] += 1
        out[col.reference_pos] = c
    return out

def consensus_ref(bam, pos0):
    c = window_pileup(bam, pos0, pos0 + 1).get(pos0, collections.Counter())
    c.pop(ALT, None)
    return c.most_common(1)[0][0] if c else "?"

def sample_profile(name, bam):
    print("\n==== %s ====" % name)
    rows = []
    for a in bam.fetch(CHROM, POS0, POS0 + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        rows.append(a)
    refbase = consensus_ref(_bam_t_if_t(name), POS0)
    lens = collections.Counter(readlen(a) for a in rows)
    print("reads spanning site (primary):", len(rows), "read lengths:", dict(lens))
    ends_ref, ends_alt, n_ref, n_alt, n_oth = [], [], 0, 0, 0
    for a in rows:
        qp = None
        for col in a.get_aligned_pairs(matches_only=True):
            if col[0] == POS0:
                qp = col[1]
                break
        base = None
        if qp is not None:
            base = a.query_sequence[qp].upper()
        bq = int(a.query_qualities[qp]) if qp is not None and a.query_qualities else None
        if base == ALT:
            n_alt += 1
            if qp is not None:
                ends_alt.append(min(qp, readlen(a) - 1 - qp))
        elif base == REF and refbase == REF:
            n_ref += 1
            if qp is not None:
                ends_ref.append(min(qp, readlen(a) - 1 - qp))
        elif base is not None:
            n_oth += 1
    print("REF=%d ALT=%d OTHER=%d (ref consensus base at site = %s)" % (n_ref, n_alt, n_oth, refbase))
    print("REF end_dist:", dict(sorted(collections.Counter(ends_ref).items())))
    print("ALT end_dist:", dict(sorted(collections.Counter(ends_alt).items())))
    # full mismatch map for ALT reads
    print("-- alt read detail --")
    for a in rows:
        qp = qp_at(a, POS0)
        if qp is None or a.query_sequence is None:
            continue
        if a.query_sequence[qp].upper() != ALT:
            continue
        mms = []
        for col in a.get_aligned_pairs(matches_only=True):
            rp2, q2 = col
            if q2 is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q2].upper()
            bq2 = int(a.query_qualities[q2]) if a.query_qualities else None
            if rp2 != POS0 and b != refbase and bq2 is not None and bq2 >= 25:
                mms.append("%+d:%s>%s@q%d" % (rp2 - POS0, refbase, b, bq2))
            elif rp2 != POS0 and b != refbase:
                mms.append("%+d:%s>%s@lowbq" % (rp2 - POS0, refbase, b))
        try: nm = int(a.get_tag("NM"))
        except Exception: nm = None
        print("  %s rev=%s mapq=%d bq=%d end_dist=%d nm=%s ins=%d softclip=%d mate=%s:%d(mrev=%s) other_mm=%s" % (
            a.query_name[-12:], a.is_reverse, int(a.mapping_quality), bq,
            min(qp, readlen(a) - 1 - qp), nm, abs(a.template_length),
            sum(l for op, l in (a.cigartuples or []) if op == 4),
            bam.get_reference_name(a.next_reference_id) if a.mate_is_mapped else "NA",
            a.next_reference_start + 1 if a.mate_is_mapped else -1,
            a.mate_is_reverse if a.mate_is_mapped else None, mms if mms else "none"))
    return rows

_bam_t = None
def _bam_t_if_t(name):
    return _bam_t

def main():
    global _bam_t
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    _bam_t = bt
    print("window pileup TUMOR +-15 (only positions with non-consensus calls shown):")
    w = window_pileup(bt, POS0 - FLANK, POS0 + FLANK + 1)
    for p in sorted(w):
        c = w[p]
        tot = sum(v for k, v in c.items() if k not in ("DEL/SKIP",))
        main_base, main_n = (c.most_common(1)[0] if tot else ("-", 0))
        if main_base == "." :
            continue
        nonmain = {k: v for k, v in c.items() if k != main_base} if tot else {}
        if p == POS0 or main_n != tot or (POS0 - FLANK) <= p <= (POS0 + FLANK) and main_n != tot:
            if p == POS0 or nonmain:
                print("  pos %d tot=%d maj=%s n=%d others=%s" % (p + 1, tot, main_base, main_n, nonmain))
    print("window pileup NORMAL +-15:")
    w2 = window_pileup(bn, POS0 - FLANK, POS0 + FLANK + 1)
    for p in sorted(w2):
        c = w2[p]
        tot = sum(v for k, v in c.items() if k != "DEL/SKIP")
        main_base, main_n = c.most_common(1)[0] if tot else ("-", 0)
        nonmain = {k: v for k, v in c.items() if k != main_base}
        if nonmain:
            print("  pos %d tot=%d maj=%s n=%d others=%s" % (p + 1, tot, main_base, main_n, nonmain))
    sample_profile("TUMOR", bt)
    sample_profile("NORMAL", bn)
    print("done")

if __name__ == "__main__":
    main()