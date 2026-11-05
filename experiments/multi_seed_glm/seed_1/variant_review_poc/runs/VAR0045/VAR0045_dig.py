#!/usr/bin/env python
"""VAR0045 supplementary read-level investigation (my own copy; shared script unmodified).

Extra views the stock extractor does not give:
  1. Per-alt-read detail: read name, reference span, which read END the variant sits at
     (5' vs 3'), distance in bp, mate coordinates.
  2. Full mismatch map of each alt read (all divergent positions + base qualities)
     -> distinguishes a clean single-mismatch read from a broadly-misaligned read.
  3. Reference consensus context +-30bp built from overlapping reads (no external files).
  4. Window pileup around the locus: per-position alt/other counts split by strand, to see
     whether nearby positions also carry scattered errors (damage/context artifact) and
     whether forward-strand errors concentrate.
"""
import os, sys, collections, json
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr7", 95038129, "T", "A"
POS0 = POS - 1
FLANK = 30

def cigar_ops(aln):
    ops = []
    rpos = aln.reference_start
    for op, ln in (aln.cigartuples or []):
        ops.append((op, ln, rpos))
        if op in (0, 2, 3, 7, 8):
            rpos += ln
    return ops

def mismatch_map(aln, read_seq, quals):
    """List all positions where the aligned read base differs from an expected ref base.
    Expected ref comes from consensus of reference reads in the window."""
    return None  # built after consensus is known

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()

    # ---- consensus ref sequence across window from reads aligned cleanly ----
    win_lo, win_hi = POS0 - FLANK, POS0 + FLANK + 1
    consensus = {}  # pos -> base
    for bam in (bt, bn):
        for aln in bam.fetch(CHROM, win_lo, win_hi):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if aln.is_unmapped or aln.query_sequence is None or aln.cigartuples is None:
                continue
            qseq, rpos, idx = aln.query_sequence, aln.reference_start, 0
            for op, ln in aln.cigartuples:
                if op in (4, 5):  # soft/hard clip: no query bases, no ref advance
                    continue
                if op == 0 or op == 7 or op == 8:
                    for j in range(ln):
                        p = rpos + j
                        if win_lo <= p < win_hi and idx + j < len(qseq):
                            b = qseq[idx + j].upper()
                            if b:
                                consensus.setdefault(p, collections.Counter())[b] += 1
                    rpos += ln; idx += ln
                elif op == 1:
                    idx += ln
                elif op in (2, 3):
                    rpos += ln

    refseq = {p: c.most_common(1)[0][0] for p, c in consensus.items()
              if len(c) and c.most_common(1)}
    lo_show, hi_show = POS0 - 12, POS0 + 12
    ctx = "".join(refseq.get(p, "?") for p in range(lo_show, hi_show))
    print("CONSENSUS CONTEXT  pos %d-%d  (variant position marked):" % (lo_show + 1, hi_show))
    marks = {POS0}
    out = []
    for p in range(lo_show, hi_show):
        b = refseq.get(p, "?")
        if p == POS0:
            b = "[%s]" % b
        out.append(b)
    print("   " + "".join(out))
    print("   ref base at variant: %s ; flanks: -10 %s  -5 %s  +5 %s" % (
        refseq.get(POS0),
        "".join(refseq.get(p, "?") for p in range(POS0 - 10, POS0 - 5)),
        "".join(refseq.get(p, "?") for p in range(POS0 - 4, POS0)),
        "".join(refseq.get(p, "?") for p in range(POS0 + 1, POS0 + 6))))

    # ---- per-alt-read detail in tumor ----
    print("\n==== TUMOR alt reads: full detail ====")
    alt_reads = []
    for aln in bt.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_unmapped:
            continue
        qpos = None
        for pair in aln.get_aligned_pairs():
            if pair[1] == POS0:
                qpos = pair[0]
                break
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        if base != ALT:
            continue
        qlen = aln.query_length or len(aln.query_sequence)
        bq = aln.query_qualities[qpos] if aln.query_qualities is not None else None
        strand = "-" if aln.is_reverse else "+"
        # which read end (in read coords)
        from5 = qpos
        from3 = qlen - 1 - qpos
        side5 = from5 <= from3
        rstart, rend = aln.reference_start, aln.reference_end
        dist_lo, dist_hi = POS0 - rstart, rend - 1 - POS0
        # mate
        try:
            mate_pos = aln.mate_start  # not attr; compute below
        except Exception:
            pass
        mate_ref = None
        try:
            mate_ref = aln.next_reference_start
        except Exception:
            pass
        # full mismatch profile vs consensus
        mm = []
        qseq = aln.query_sequence
        qual = aln.query_qualities
        i = 0
        r = aln.reference_start
        for op, ln in aln.cigartuples:
            if op in (0, 7, 8):
                for k in range(ln):
                    p = r + k
                    rb = refseq.get(p, None)
                    if rb is not None and qseq[i + k].upper() != rb:
                        mm.append((p, rb, qseq[i + k].upper(),
                                   int(qual[i + k]) if qual is not None else None))
                r += ln; i += ln
            elif op == 1:
                r_mm = (r, "ins", qseq[i:i + ln].upper(), [int(q) for q in qual[i:i+ln]] if qual else None)
                mm.append(r_mm); i += ln
            elif op == 2:
                mm.append((r, "del%d" % ln, None, None)); r += ln
            elif op == 4:
                mm.append((r, "softclip%d" % ln, qseq[i:i+ln].upper(), None)); i += ln
            elif op == 3:
                mm.append((r, "skip%d" % ln, None, None)); r += ln
            elif op == 5:
                mm.append((r, "hardclip%d" % ln, None, None))
        print(" read %s  strand=%s  bq=%s mapq=%d" % (aln.query_name, strand, bq, aln.mapping_quality))
        print("   readspan %d-%d (len %d) | variant %d bp from span-left, %d bp from span-right" % (
            rstart, rend, rend - rstart, dist_lo, dist_hi))
        print("   in-read offset: %d from 5' of read seq, %d from 3' (variant %s read end)"
              % (from5, from3, "near 5'-mapped-end" if side5 else "near 3'-mapped-end"))
        print("   proper_pair=%s mate_start=%s mate_unmapped=%s" % (
            aln.is_proper_pair, mate_ref, aln.mate_is_unmapped))
        print("   mismatches vs consensus (n=%d): %s" % (len(mm), mm[:8]))
        print("   end-position of read (reference_end): %d ; start %d" % (rend, rstart))
        alt_reads.append(dict(name=aln.query_name, strand=strand, bq=bq, mapq=aln.mapping_quality,
                              start=rstart, end=rend, from5=from5, from3=from3, mm=len(mm)))

    # ---- window error scan: alt/other per position, split by strand (tumor) ----
    print("\n==== TUMOR window per-position error scan (%d..%d) ====" % (POS0 - FLANK, POS0 + FLANK))
    per = {}
    for aln in bt.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_unmapped:
            continue
        for pair in aln.get_aligned_pairs():
            if pair[0] is None or pair[1] is None:
                continue
            p = pair[1]
            if not (POS0 - FLANK <= p <= POS0 + FLANK):
                continue
            b = aln.query_sequence[pair[0]].upper()
            bq = aln.query_qualities[pair[0]] if aln.query_qualities is not None else 0
            d = per.setdefault(p, dict(cov=0, alt=0, oth=0, fwd=0, rev=0, altfwd=0, altrev=0,
                                       othfwd=0, bqalt=[]))
            d["cov"] += 1
            s = "-" if aln.is_reverse else "+"
            if b != refseq.get(p, "?"):
                if b == ALT:
                    d["alt"] += 1
                    d["altfwd" if s == "+" else "altrev"] += 1
                    d["bqalt"].append(bq)
                else:
                    d["oth"] += 1
                    if s == "+":
                        d["othfwd"] += 1
    for p in sorted(per):
        if per[p]["oth"] or POS0 - 5 <= p <= POS0 + 5:
            d = per[p]
            print("  pos%d ref%s cov=%d alt=%d(f%d/r%d) oth=%d(f%d) altBQ=%s" % (
                p + 1, refseq.get(p, "?"), d["cov"], d["alt"], d["altfwd"], d["altrev"],
                d["oth"], d["othfwd"], sorted(d["bqalt"])))

    # ---- normal: any low-BQ A at the site; what is the single 'other' base? ----
    print("\n==== NORMAL site detail ====")
    for aln in bn.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_unmapped:
            continue
        for pair in aln.get_aligned_pairs():
            if pair[1] == POS0 and pair[0] is not None:
                b = aln.query_sequence[pair[0]].upper()
                if b != REF:
                    bq = aln.query_qualities[pair[0]] if aln.query_qualities is not None else None
                    print("  non-ref read: %s base=%s bq=%s mapq=%d strand=%s" % (
                        aln.query_name, b, bq, aln.mapping_quality,
                        "-" if aln.is_reverse else "+"))

    # ---- strand balance of ALL reads at the site, tumor (orientation sanity) ----
    print("\n==== TUMOR read orientation at site ====")
    c = collections.Counter()
    for aln in bt.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_unmapped:
            continue
        s = "-" if aln.is_reverse else "+"
        first = (not aln.is_read2) if aln.is_paired else None
        c[(s, "r1" if first is True else ("r2" if first is False else "?"))] += 1
    print("  " + str(dict(c)))

    bt.close(); bn.close()

    json.dump({"alt_reads_detail": alt_reads,
               "ref_context": {str(p): refseq.get(p) for p in range(POS0 - 15, POS0 + 16)}},
              open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0045/evidence_extra.json", "w"),
              indent=1)

if __name__ == "__main__":
    main()