#!/usr/bin/env python
"""Custom deeper read-level look at chr22:30118352 A>G (VAR0044).
Only touches the two alignment files via bam_access. Read-only."""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr22", 30118352
POS0 = POS1 - 1

def local_seq(bam):
    # reference basis around the locus: fetch a small region
    start = POS0 - 60
    end = POS0 + 60
    seq = bam.fetch(CHROM, start, end)
    return seq

def mismatch_positions(aln):
    """Return list of (ref_pos, query_pos, refbase, altbase, bq) using MD/CG or direct via get_aligned_pairs."""
    out = []
    try:
        pairs = aln.get_aligned_pairs(matches_only=True)
    except Exception:
        return out
    seq = aln.query_sequence
    quals = aln.query_qualities
    for rp, qp in pairs:
        if rp is None or qp is None:
            continue
        out.append((rp, qp))
    return out

def profile(bam, label):
    print(f"===== {label} =====")
    print("-- reference-context local scan: per-base non-ref counts in +/-60bp window --")
    # window scan: count reads per column and non-ref base distribution
    win_counts = {}
    for col in bam.pileup(CHROM, POS0 - 60, POS0 + 61, truncate=False, stepper="nofilter",
                          max_depth=1000, min_base_quality=0):
        refp = col.reference_pos + 1
        bases = collections.Counter()
        for pr in col.pileups:
            if pr.query_position is None: continue
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary: continue
            b = aln.query_sequence[pr.query_position].upper()
            if b in "ACGT": bases[b] += 1
        win_counts[refp] = bases
    for p in sorted(win_counts):
        c = win_counts[p]
        tot = sum(c.values())
        if tot and p != POS1:
            top = c.most_common(1)[0]
            if top[1] < tot:  # any non-consensus site
                print(f"  local mismatch context pos {p}: {dict(c)}")
    # print consensus at locus itself for reference
    c = win_counts.get(POS1, collections.Counter())
    print(f"  locus pos {POS1}: {dict(c)}")

    print("-- ALT reads detail --")
    alt_reads = []
    ref_reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None: continue
            b = aln.query_sequence[pr.query_position].upper()
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary: continue
            qp = pr.query_position
            qlen = aln.query_length or len(aln.query_sequence)
            d = dict(
                name=aln.query_name, base=b, strand=("-" if aln.is_reverse else "+"),
                bq=(aln.query_qualities[qp] if aln.query_qualities else None),
                mapq=aln.mapping_quality,
                end_dist=min(qp, qlen - 1 - qp),
                ref_start=aln.reference_start + 1, ref_end=aln.reference_end,
                cigar=aln.cigarstring,
                nm=(aln.get_tag("NM") if aln.has_tag("NM") else None),
                mate_start=(aln.next_reference_start + 1),
                proper=aln.is_proper_pair,
                softclip=sum(l for o, l in (aln.cigartuples or []) if o == 4),
            )
            (alt_reads if b == "G" and d["base"] == "G" else ref_reads).append(d)
    for r in alt_reads:
        print(f"  ALT {r['name']} {r['strand']} bq={r['bq']} mq={r['mapq']} endDist={r['end_dist']} "
              f"start={r['ref_start']} end={r['ref_end']} mate={r['mate_start']} proper={r['proper']} "
              f"cigar={r['cigar']} nm={r['nm']} sc={r['softclip']}")
    print(f"  alt total={len(alt_reads)}")
    # distinct full-fragment signatures
    frags = collections.Counter((r['ref_start'], r['ref_end']) for r in alt_reads)
    print(f"  distinct (start,end) among alt reads: {frags}")

    print("-- all non-ref reads at locus (incl duplicates) --")
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None: continue
            b = aln.query_sequence[pr.query_position].upper()
            if b == "G" and b.upper() in ("G",):
                pass
            if b in ("G",):
                flag = []
                if aln.is_duplicate: flag.append("DUP")
                if aln.is_secondary: flag.append("SEC")
                if aln.is_supplementary: flag.append("SUPP")
                if aln.is_qcfail: flag.append("QCFAIL")
                print(f"  G-read {aln.query_name} {'-' if aln.is_reverse else '+'} "
                      f"bq={aln.query_qualities[pr.query_position] if aln.query_qualities else '-'} "
                      f"mq={aln.mapping_quality} flag={'|'.join(flag) or 'ok'}")

    # mismatch position distribution on reverse-strand reads near ends (artifact check)
    print("-- CIGAR/indel context near locus on all reads (±5bp) --")
    indels_near = 0
    for aln in bam.fetch(CHROM, POS0 - 2, POS0 + 2):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary: continue
        for op, ln in (aln.cigartuples or []):
            if op in (1, 2):
                print(f"  indel read {aln.query_name} op={op} len={ln}")
                indels_near += 1
    print(f"  reads with indel ops overlapping locus window: {indels_near}")

bt = bam_access.open_tumor()
profile(bt, "TUMOR")
bt.close()
bn = bam_access.open_normal()
profile(bn, "NORMAL")
bn.close()