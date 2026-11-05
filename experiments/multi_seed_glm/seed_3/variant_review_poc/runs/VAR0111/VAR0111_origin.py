#!/usr/bin/env python
"""Position-origin analysis for VAR0111: distribution of alignment reference_start
for REF vs ALT carrying reads at the locus, and the original-read cycle position
of the focal base (accounting for clipping and reverse strand).
"""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 28190250, "G", "A"
POS0 = POS1 - 1


def base_at(aln, pos0):
    for q, r in aln.get_aligned_pairs():
        if r == pos0:
            if q is None:
                return None, None
            b = aln.query_sequence[q].upper() if aln.query_sequence else None
            bq = int(aln.query_qualities[q]) if aln.query_qualities else None
            return b, bq
    return None, None


def dump(bam, tag):
    ref_starts = []
    alt_info = []
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        b, bq = base_at(aln, POS0)
        if b is None:
            continue
        # original cycle of the focal base:
        # for '+' reads: cycle = qpos+1 ; for '-' reads: cycle = qlen - qpos
        qpos, qlen = None, None
        for q, r in aln.get_aligned_pairs():
            if r == POS0 and q is not None:
                qpos = q
                break
        qlen = aln.query_length
        cycle = (qpos + 1) if not aln.is_reverse else (qlen - qpos) if (qpos is not None and qlen) else None
        frac_from_end = None
        if qpos is not None and qlen:
            frac_from_end = min(qpos, qlen - 1 - qpos) / qlen
        entry = dict(base=b, bq=bq, start=int(aln.reference_start), rev=aln.is_reverse,
                     mapq=aln.mapping_quality, cig=aln.cigarstring, qpos=qpos, qlen=qlen,
                     cycle=cycle, frac=round(frac_from_end, 3) if frac_from_end is not None else None)
        if b == ALT:
            alt_info.append(entry)
        elif b == REF:
            ref_starts.append(entry)
    print(f"== {tag.upper()} ==")
    print(" ALT reads (start, cycle-from-original-5prime, frac-from-end):")
    for e in alt_info:
        print("  ", {k: e[k] for k in ("start", "cycle", "frac", "bq", "rev", "mapq", "cig")})
    hist = collections.Counter()
    for e in ref_starts:
        off = POS0 - e["start"]
        hist[off] += 1
    print(" REF reads: offset of locus from reference_start (POS0 - start); negative=start is upstream:")
    print("  ", dict(sorted(hist.items())))
    # how many ref reads have start within 28190231..28190234?
    banded = sum(1 for e in ref_starts if 28190231 <= e["start"] <= 28190234)
    print(f"  ref reads with start in [28190231-28190234]: {banded}/{len(ref_starts)}")
    n_before = sum(1 for e in ref_starts if e["start"] < 28190231)
    print(f"  ref reads with start < 28190231 (i.e. extending upstream past the alt-start band): {n_before}")
    hist2 = collections.Counter()
    for e in ref_starts:
        if e["frac"] is not None:
            hist2[round(e["frac"], 1)] += 1
    print("  ref frac-from-end histogram:", dict(sorted(hist2.items())))
    hist3 = collections.Counter()
    for e in ref_starts:
        if e["cycle"] is not None:
            hist3[e["cycle"] // 10] += 1
    print("  ref cycle decade histogram:", dict(sorted(hist3.items())))


for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    dump(bam, name)
    bam.close()