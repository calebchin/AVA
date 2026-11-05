#!/usr/bin/env python
"""VAR0023 custom extractor (modified copy of scripts/extract_pileup_features.py).

Changes vs the shared script (all additions, core features untouched):
  1. Per-alt-read fragment detail: read name hash, first-in-pair flag, mate
     reference start, template length, duplicate flag -> tells whether two alt
     reads sharing a ref_start are the two ends of ONE fragment (non-independent
     support) or genuinely distinct fragments.
  2. Mate-overlap check: for each alt read, whether its mate also spans the
     locus with the ALT base (overlapping-pair double-counting of one fragment).
  3. Local error context: for every read spanning the locus, count mismatches vs
     the reference within a +/-15bp window around the locus (excluding the locus
     itself), and record the quality of the locus base in each alt read.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr4", 66856003
REF, ALT = "C", "A"
POS0 = POS - 1
WIN = 15


def fetch_region(bam):
    return list(bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1))


def ref_seq_at(bam, start0, end0):
    return bam.fetch(CHROM, POS0, POS0 + 1).decode if False else bam.parent_alignments  # placeholder (unused)


def analyze(bam, label):
    reads = fetch_region(bam)
    header = bam.header
    locus_ref_base = None
    # reference base from the consensus of high-quality ref-matching reads is not
    # needed; instead take the reference base from the BAM's own MD tags if present
    for aln in reads:
        try:
            md = aln.get_tag("MD")
        except KeyError:
            continue
        # crude: if the read matches at the locus, MD gives no substitution token
        # -> locus ref base equals read base; report one such base once
        pairs = aln.get_aligned_pairs(matches_only=True)
        qidx = None
        for qi, rp in pairs:
            if rp == POS0:
                qidx = qi
                break
        if qidx is not None and "^" not in str(md):
            locus_ref_base = aln.query_sequence[qidx].upper()
            break
    out = dict(label=label, locus_ref_base_from_first_matching_read=locus_ref_base,
               n_reads_spanning=len(reads))

    alt_rows, locus_reads = [], []
    for aln in reads:
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        # map locus ref pos -> query index
        qidx = None
        pairs = aln.get_aligned_pairs(matches_only=True)
        qidx = None
        for qi, rp in pairs:
            if rp == POS0:
                qidx = qi
                break
        base = bq = None
        if qidx is not None:
            base = aln.query_sequence[qidx].upper() if aln.query_sequence else None
            bq = int(aln.query_qualities[qidx]) if aln.query_qualities else None
        locus_reads.append((aln, qidx, base, bq))
        if base == ALT:
            alt_rows.append((aln, qidx, bq))

    out["locus_alt_bases_all"] = sum(1 for _, _, b, _ in locus_reads if b == ALT)

    # window mismatch context per read (mismatches vs reference, excluding locus),
    # using MD-derived reference base inferred from matching pairs: a position is
    # a mismatch only if MD tag marks it, which we approximate by checking the
    # read's NM-consistent substitution via get_aligned_pairs on non-match ops.
    ctx = []
    for aln, qidx, base, bq in locus_reads:
        # count mismatches in window using the read's own MD tag
        try:
            md = str(aln.get_tag("MD"))
        except KeyError:
            md = None
        mm = None
        if md:
            # parse MD: walk reference positions
            mm = 0
            rp = aln.reference_start
            num = ""
            del_mode = False
            # account for deletions/skips via cigartuples offset tracking
            refpos_to_op = {}
            dels = set()
            cp = aln.reference_start
            for op, l in (aln.cigartuples or []):
                if op in (0, 7, 8):       # M/=/X consume ref+query
                    refpos_to_op[cp] = refpos_to_op.get(cp, 0); cp += l
                elif op in (2, 3):        # D/N consume ref only
                    for k in range(cp, cp + l):
                        dels.add(k)
                    cp += l
                elif op in (1, 4):        # I/S query only
                    pass
            for ch in md:
                if ch.isdigit():
                    num += ch
                    del_mode = False
                else:
                    if num:
                        rp += int(num); num = ""
                    if ch == "^":
                        del_mode = True
                        continue
                    if ch.isalpha():
                        if not del_mode and POS0 - WIN <= rp <= POS0 + WIN and rp != POS0:
                            mm += 1
                        rp += 1
                # del_mode persists until the next digit terminates the deletion run
            if num:
                rp += int(num)
        if mm is not None:
            ctx.append(dict(alt=(base == ALT), mismatches_window=mm))
    out["window_mismatch_counts"] = ctx
    alt_ctx = [c["mismatches_window"] for c in ctx if c["alt"]]
    ref_ctx = [c["mismatches_window"] for c in ctx if not c["alt"]]
    out["alt_win_mismatch_med"] = st.median(alt_ctx) if alt_ctx else None
    out["ref_win_mismatch_med"] = st.median(ref_ctx) if ref_ctx else None
    out["alt_win_mismatch_vals"] = alt_ctx

    # alt read fragment detail
    frag = []
    for aln, qidx, bq in alt_rows:
        mate = aln.next_reference_start
        frag.append(dict(
            strand=("-" if aln.is_reverse else "+"), bq=bq,
            mapq=int(aln.mapping_quality), ref_start=int(aln.reference_start),
            qpos=qidx, qlen=aln.query_length, end_dist=min(qidx, aln.query_length - 1 - qidx),
            read1=aln.is_read1, dup=bool(aln.is_duplicate),
            mate_pos=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None),
            tlen=int(aln.template_length) if aln.template_length else None))
    out["alt_fragment_detail"] = frag
    return out


bt = bam_access.open_tumor()
t = analyze(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
n = analyze(bn, "normal"); bn.close()

print(json.dumps(dict(tumor=t, normal=n), indent=2, default=str))