#!/usr/bin/env python
"""Clean fetch-based read-level audit for VAR0286 chr12:85701891 G>T.
Enumerates every primary read spanning the site; prints base, BQ, MQ, strand,
NM, read length, start/end, and explicit mismatch positions vs the reference
(bases decoded via pileup reference from the bam fetch of the region).
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS0, REF, ALT = "chr12", 85701890, "G", "T"
WIN = 8

def audit(tag, bam):
    aln_all = list(bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1))
    # reference sequence from the first read's MD-less route: use pysam faidx unavailable,
    # so derive reference from pileup consensus is circular; instead print per-read
    # aligned base at the site and the read's base context +/-6 around the site.
    print(f"=== {tag}: {len(aln_all)} fetched reads (any over flag region) ===")
    for aln in aln_all:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            tagf = "SEC" if (aln.is_secondary or aln.is_supplementary) else ("DUP" if aln.is_duplicate else "QCFAIL")
            print(f"  [{tagf}] skip {aln.query_name}")
            continue
        # locate query offset of POS0 via reference positions
        qpos = None
        rp = aln.reference_start
        cq = 0
        for op, ln in (aln.cigartuples or []):
            if op in (0, 7, 8):
                if rp <= POS0 < rp + ln:
                    qpos = cq + (POS0 - rp)
                    break
                rp += ln; cq += ln
            elif op in (1, 4):
                cq += ln
            elif op in (2, 3):
                rp += ln
        if qpos is None:
            print(f"  no-aligned-base {aln.query_name} start={aln.reference_start+1}")
            continue
        seq = aln.query_sequence
        qual = aln.query_qualities
        base = seq[qpos].upper()
        bq = int(qual[qpos]) if qual else -1
        # context: query bases qpos-6..qpos+6 with their reference coords
        ctx = []
        for d in range(-6, 7):
            qq = qpos + d
            if 0 <= qq < len(seq):
                ctx.append(seq[qq].upper())
            else:
                ctx.append(".")
        # count mismatches vs the pileup reference at this site: use MD tag if present
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
        print(f"  {aln.query_name} st={aln.reference_start+1} end={aln.reference_end} len={aln.query_length} "
              f"strand={'-' if aln.is_reverse else '+'} MQ={aln.mapping_quality} base={base} BQ={bq} "
              f"NM={nm} MD={md} proper={aln.is_proper_pair} clipS={sum(l for o,l in (aln.cigartuples or []) if o==4)} "
              f"ctx={''.join(ctx)}")

audit("TUMOR", bam_access.open_tumor())
audit("NORMAL", bam_access.open_normal())