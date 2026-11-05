#!/usr/bin/env python
"""Custom read-level view for VAR0033: per-read detail, NM background,
mismatch context around the locus, and strand/mate info."""
import os, sys, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access, pysam

CHROM, POS1, REF, ALT = "chr10", 129752541, "C", "T"
POS0 = POS1 - 1
FLANK = 12  # check mismatches within +/-12bp of the locus

def inspect(bam, name):
    fwd_alt = rev_alt = 0
    alt_reads, ref_nm, alt_nm = [], [], []
    read_len = collections.Counter()
    mm_ctx = collections.Counter()  # offset relative to POS0 among alt reads
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            strand = "-" if aln.is_reverse else "+"
            read_len[aln.query_length] += 1
            # NM (tag) and per-read mismatch count within flank window
            nm_tag = aln.get_tag("NM") if aln.has_tag("NM") else None
            # count mismatches in window around locus
            mm_offsets = []
            start0 = max(POS0 - FLANK, aln.reference_start)
            end0 = min(POS0 + FLANK, aln.reference_end)
            for rp, qb in aln.get_aligned_pairs(matches_only=True):
                if rp is None or qb is None:
                    continue
                if start0 <= rp <= end0:
                    rb = aln.get_reference_sequence()
                    # cheaper: compare via reference base from get_reference_sequence mapping
            # simpler: iterate aligned pairs and use parent BAM reference via aln
            mm_offsets = []
            for rp, qo in aln.get_aligned_pairs(matches_only=True):
                if rp is None or qo is None:
                    continue
                if start0 <= rp <= end0:
                    rbase = aln.query_sequence[qo].upper()
                    # need reference base: use pileup-free approach via pysam ref? use get_reference_sequence index
            # Use a different approach: fetch reference via bam reference
            rec = dict(qname=aln.query_name, strand=strand, base=base,
                       bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                       mq=aln.mapping_quality, nm=nm_tag,
                       start=aln.reference_start, end=aln.reference_end,
                       rlen=aln.query_length,
                       mate=aln.next_reference_start,
                       softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4)) \
                  if aln.query_qualities else None
            rec = dict(qname=aln.query_name, strand=strand, base=base,
                       bq=int(aln.query_qualities[qpos]), mq=aln.mapping_quality,
                       nm=nm_tag, start=aln.reference_start, end=aln.reference_end,
                       rlen=aln.query_length, mate=aln.next_reference_start,
                       softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4))
            if base == ALT:
                alt_reads.append(rec)
                if strand == "+":
                    fwd_alt += 1
                else:
                    rev_alt += 1
            elif nm_tag is not None and base == REF or base == ALT:
                pass
            if nm_tag is not None:
                if base == REF:
                    ref_nm.append(nm_tag)
                else:
                    alt_nm.append(nm_tag)
    print(f"=== {name} ===")
    print(f"alt counts fwd/rev: {fwd_alt}/{rev_alt}")
    print(f"read lengths: {dict(read_len)}")
    if ref_nm:
        print(f"ref NM: n={len(ref_nm)} med={st.median(ref_nm)} mean={st.mean(ref_nm):.2f} max={max(ref_nm)}")
        print("ref NM hist:", dict(sorted(collections.Counter(ref_nm).items())))
    if alt_nm:
        print(f"alt NM: med={st.median(alt_nm)} max={max(alt_nm)}")
    for r in alt_reads:
        print("  ALT", r)
    return alt_reads

t = inspect(bam_access.open_tumor(), "TUMOR")
n = inspect(bam_access.open_normal(), "NORMAL")

# For alt reads, examine full mismatch pattern: print the read's aligned mismatches
# against the reference across the whole read (requires reference sequence access)
def mismatch_profiles(bam, alt_reads, name):
    ref_f = bam.references
    for r in alt_reads:
        alns = bam.fetch(CHROM, r["start"], r["start"] + 1)
        pass

print("\ndone")