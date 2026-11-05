#!/usr/bin/env python
"""Custom view 2 for VAR0328: NM-tag baselines, alt-read NM detail, local context via pileup."""
import os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS, REF, ALT = "chr8", 137228505, "C", "T"
POS0 = POS - 1

def nm_tag(aln):
    try:
        return int(aln.get_tag("NM"))
    except (KeyError, TypeError):
        return None

def report(sample_name, opener):
    bam = opener()
    print(f"=== {sample_name} ===")
    refnm, altnm = [], []
    alt_reads = []
    for aln in bam.fetch(CHROM, POS0 - 200, POS0 + 200):  # wider window for NM baseline
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        n = nm_tag(aln)
        # does it span our locus?
        spans = False
        refe = aln.reference_end
        if aln.reference_start <= POS0 and (refe is None or POS0 < refe) and refe is not None:
            spans = True
        if spans is False:
            if n is not None:
                refnm.append(n)
            continue
        qpos = None
        for qp, rp in aln.get_aligned_pairs():
            if rp == POS0:
                qpos = qp
                break
        base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
        if base == ALT:
            altnm.append(n)
            alt_reads.append((aln.query_name, aln.reference_start + 1, aln.next_reference_start + 1,
                              aln.mapping_quality, n, "-" if aln.is_reverse else "+"))
        elif n is not None:
            refnm.append(n)
    if refnm:
        s = sorted(refnm)
        print(f"region NM baseline (reads near locus, incl non-spanning): n={len(s)} "
              f"median={s[len(s)//2]} mean={st.mean(s):.1f} p90={s[int(0.9*len(s))]} max={s[-1]}")
    print(f"alt NM list: {altnm}; NM distribution over read lengths ~100bp typical WGER")
    for r in alt_reads:
        print("ALT read:", r)
    # insert-size / mate sanity for alt reads printed above is via next_reference_start
    bam.close()

report("tumor", bam_access.open_tumor)
report("normal", bam_access.open_normal)