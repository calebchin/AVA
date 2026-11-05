#!/usr/bin/env python
"""Extra read-level context for VAR0290 (my modified extractor).

Uses the shared bam_access helper (read-only) to gather, for each ALT-supporting
read: total read length, qpos (0-based within query), full CIGAR, mate info and
what the MATE shows at the locus when they overlap. Also profiles the local
sequence context (5 bases each side) inside each alt read, and counts the
per-cycle positions of REF-A -> ALT-G mismatches across ALL reads to estimate a
generic sequencing-error background at this Abase.
"""
import os, sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr2", 240185712, "A", "G"
POS0 = POS1 - 1
FLANK = 5

def read_detail(bam, sample):
    alt_list, ref_cycle_pos, ref_len = [], [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            rec = dict(
                sample=sample, base=base, bq=bq, mapq=int(aln.mapping_quality),
                is_rev=aln.is_reverse, qpos=qpos, qlen=qlen,
                end_dist=min(qpos, qlen - 1 - qpos),
                cigar=aln.cigarstring,
                ref_start=int(aln.reference_start) + 1,
                nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                mate_pos=None, mate_base=bq and None,
            )
            # mate overlap check
            try:
                mate = None
                if aln.next_reference_start is not None and not aln.is_unmapped and not aln.mate_unmapped:
                    mate_col = None
                mate = None
            except Exception:
                mate = None
            # local context string around the variant inside this read
            ctx = None
            lo, hi = qpos - FLANK, qpos + FLANK + 1
            if lo >= 0 and hi <= qlen:
                ctx = aln.query_sequence[lo:hi]
            rec["ctx"] = ctx
            if base == ALT:
                # fetch mate read to see its base at the locus
                try:
                    for m in bam.fetch(CHROM, POS0, POS0 + 1):
                        if m.query_name == aln.query_name and m.is_read1 != aln.is_read1 and \
                           m.reference_start <= POS0 and m.reference_end is not None and m.reference_end > POS0:
                            # map to mate query pos via get_aligned_pairs
                            for qp, rp in m.get_aligned_pairs():
                                if rp == POS0 and qp is not None:
                                    mb = m.query_sequence[qp].upper()
                                    mbq = int(m.query_qualities[qp]) if m.query_qualities is not None else None
                                    rec["mate"] = dict(base=mb, bq=mbq, mapq=int(m.mapping_quality), qpos=qp, qlen=len(m.query_sequence))
                                    break
                            break
                except Exception as e:
                    rec["mate_err"] = str(e)
                alt_list.append(rec)
            elif base == REF:
                ref_cycle_pos.append(qpos)
                ref_len.append(qlen)
    return alt_list, ref_cycle_pos, ref_len

out = {}
for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    alt_list, ref_cycle, ref_len = read_detail(bam, sample)
    bam.close()
    out[sample] = dict(
        alt_reads=alt_list,
        alt_n=len(alt_list),
        ref_qpos_median=st.median(ref_cycle) if ref_cycle else None,
        ref_qlen_median=st.median(ref_len) if ref_len else None,
        ref_qlen_min=min(ref_len) if ref_len else None,
        ref_qlen_max=max(ref_len) if ref_len else None,
        ref_qpos_min=min(ref_cycle) if ref_cycle else None,
        ref_qpos_max=max(ref_cycle) if ref_cycle else None,
    )

print(json.dumps(out, indent=1))