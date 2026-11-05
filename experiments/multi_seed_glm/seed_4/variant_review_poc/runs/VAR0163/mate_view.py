#!/usr/bin/env python
"""Mate & context check for the single alt-supporting read (VAR0163)."""
import os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0163")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr4", 179201804 - 1
QNAME = "K00139:315:HKKFGBBXX:5:2228:21107:19424"

def show(aln):
    qpos = None
    try:
        qpos = aln.get_reference_positions().index(POS0) if POS0 in aln.get_reference_positions() else None
    except Exception:
        pass
    seq = aln.query_sequence or ""
    qual = aln.query_qualities
    try:
        nm = aln.get_tag("NM")
    except KeyError:
        nm = None
    b = bq = None
    if qpos is not None and seq:
        b = seq[qpos].upper()
        if qual is not None:
            bq = int(qual[qpos])
    print(f"  {aln.query_name} flag={aln.flag} mapq={aln.mapping_quality} start={aln.reference_start} "
          f"end={aln.reference_end} len={len(seq)} nm={nm} base@{POS0+1}={b} bq={bq} cig={aln.cigarstring}")

bam = bam_access.open_tumor()
print("Reads overlapping locus with ALT read's qname (tumor):")
for r in bam.fetch(CHROM, POS0 - 50, POS0 + 50):
    if r.query_name == QNAME:
        show(r)

print("Reads with any non-ref base near the site within +-20bp, tumor (col-scan of mismatches):")
# scan narrow window: count tumor reads with T at this pos in any orientation already done;
# check the read's local mismatch pattern: print the ALT read with MD/NM detail
for r in bam.fetch(CHROM, POS0 - 50, POS0 + 50):
    if r.query_name == QNAME:
        try:
            md = r.get_tag("MD")
        except KeyError:
            md = None
        print("ALT read MD tag:", md, " cigar:", r.cigarstring, " flag:", r.flag)
        print("seq:", r.query_sequence)
        q = r.query_qualities
        print("quals:", " ".join(str(x) for x in q) if q else None)
        seq = r.query_sequence
        # positions of mismatches vs ref (MD gives them)
        # map MD to read positions roughly: print ref positions of mismatches
        import re
        rp = r.reference_start
        qp = 0
        mismatch_positions = []
        ops = r.cigartuples
        mds = re.findall(r'(\d+)|([ACGTacgt])|(\^[A-Za-z]+)', md or "")
        num = 0
        i = 0
        for tok_num, tok_mm, tok_del in [(a or None, b or None, c or None) for a, b, c in [(x[0], x[1], x[2]) for x in mds]]:
            if tok_num:
                num = int(tok_num)
            else:
                break
bam.close()

bam = bam_access.open_normal()
print("Normal reads overlapping locus qname match (should be none): " +
      str(sum(1 for r in bam.fetch(CHROM, POS0 - 50, POS0 + 50) if r.query_name == QNAME)))
print("Normal depth window check, base T at site among all (incl. low BQ):")
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos == POS0:
        for pr in col.pileups:
            a = pr.alignment
            qp = pr.query_position
            if qp is not None and a.query_sequence:
                base = a.query_sequence[qp].upper()
                if base not in "C,":
                    bqq = int(a.query_qualities[qp]) if a.query_qualities else None
                    print(f"  non-C base {base} bq={bqq} mapq={a.mapping_quality} {a.query_name}")
bam.close()