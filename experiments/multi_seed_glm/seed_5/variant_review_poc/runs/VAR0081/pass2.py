#!/usr/bin/env python
"""Pass 2: per-position consensus + non-consensus base counts vs read position,
indel CIGAR ops near the locus, and read-position dependency of the alt call."""
import json, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr7", 105598605
W = 120


def walk(aln):
    """yield (ref_pos0, query_offset, op) for M ops and record I/D positions."""
    ref_pos = aln.reference_start
    qi = 0
    for op, l in (aln.cigartuples or []):
        if op == 5:
            continue
        if op == 4:
            qi += l
        elif op in (2, 3):
            ref_pos += l
        elif op in (0, 7, 8):
            for k in range(l):
                yield ref_pos + k, qi + k, 0
            ref_pos += l
            qi += l
        elif op == 1:
            for k in range(l):
                yield None, qi + k, 1
            qi += l
        else:
            ref_pos += l


def analyze(bam, tag):
    lo, hi = POS0 - W, POS0 + W + 1
    counts = {p: {} for p in range(lo, hi)}
    indels = []
    nreads = 0
    for aln in bam.fetch(CHROM, lo, hi):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        nreads += 1
        seq = aln.query_sequence
        for op, l in (aln.cigartuples or []):
            if op in (1, 2) and POS0 - 30 <= (aln.reference_start + max(0, 0)) <= POS0 + 30:
                pass
        # record indel events with anchor position
        ref_pos = aln.reference_start
        for op, l in (aln.cigartuples or []):
            if op == 1:
                indels.append((tag, "I", ref_pos, l, aln.query_sequence[0:0] or "", int(aln.mapping_quality)))
            elif op == 2:
                indels.append((tag, "D", ref_pos, l, "", int(aln.mapping_quality)))
            ref_pos += l if op in (0, 2, 3, 7, 8) else (0 if op in (1, 4, 5) else l)
        for rp, qoff, op in walk(aln):
            if rp is not None and lo <= rp < hi and seq:
                b = seq[qoff].upper()
                counts[rp][b] = counts[rp].get(b, 0) + 1
    # consensus
    lines = []
    for p in range(lo, hi):
        c = counts[p]
        if not c:
            continue
        srt = sorted(c.items(), key=lambda kv: -kv[1])
        cons = srt[0]
        others = {b: n for b, n in srt[1:] if n >= 3}
        d = sum(c.values())
        flag = ""
        if others:
            flag = " <== "
        obs = " ".join(f"{b}:{n}" for b, n in srt if n >= 2)
        lines.append((p + 1, d, cons[0], cons[1], obs, flag))
    return lines, indels, nreads


for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    lines, indels, nreads = analyze(bam, tag)
    bam.close()
    print(f"===== {tag} (reads in window: {nreads}) =====")
    # print only lines with a secondary base at n>=3, plus the region around the variant
    print("-- variant neighborhood (1-based 105598596-105598616):")
    for p1, d, cons, n, obs, flag in lines:
        if 105598596 <= p1 <= 105598618:
            print(f"  {p1} c={cons} n={n} depth={d} | {obs}{flag}")
    print("-- positions with secondary alleles (count>=3):")
    for p1, d, cons, n, obs, flag in lines:
        if flag:
            print(f"  {p1} c={cons} n={n} depth={d} | {obs}")
    print("-- indels in window:", [i for i in indels][:40], " total:", len(indels))