#!/usr/bin/env python
"""Follow-up: ref-read baseline (NM, BQ at locus), and identity of reads carrying
stray neighboring mismatches at offsets -3/-2/-1 in tumor. Read-level only."""
import sys, json
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr6", 64138235, "G", "A"
pos0 = POS1 - 1

bt = bam_access.open_tumor()
reads = []
for col in bt.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != pos0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        if pr.query_position is None or aln.query_sequence is None:
            continue
        b = aln.query_sequence[pr.query_position].upper()
        bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None
        nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
        reads.append(dict(qname=aln.query_name, base=b, bq=bq, strand="-" if aln.is_reverse else "+",
                          start=int(aln.reference_start), nm=nm))
bt.close()

ref_r = [r for r in reads if r["base"] == REF]
alt_r = [r for r in reads if r["base"] == ALT]
from collections import Counter
print("tumor ref NM dist:", Counter(r["nm"] for r in ref_r))
print("tumor alt NM dist:", Counter(r["nm"] for r in alt_r))
print("tumor ref BQ dist (<=20 shown):", Counter(r["bq"] for r in ref_r if r["bq"] is not None and r["bq"] <= 20),
      "| n_ref:", len(ref_r))
print("tumor ref BQ<=11 count:", sum(1 for r in ref_r if r["bq"] is not None and r["bq"] <= 11))
print("tumor ref strand fwd/rev:", Counter(r["strand"] for r in ref_r))
print("alt NM>1 details:", [(r["qname"], r["nm"], r["bq"]) for r in alt_r if r["nm"] and r["nm"] > 1])

# Which reads carry A (alt-call) at offsets -4..-1? Same reads as the 5 alt reads?
for off in (-4, -3, -2, -1):
    p = pos0 + off
    carry = []
    bt = bam_access.open_tumor()
    for col in bt.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            q = int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None
            if b == ALT:
                nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
                carry.append((aln.query_name, q, "-" if aln.is_reverse else "+", p + 1, nm))
    bt.close()
    print(f"offset {off} (refpos {p+1}) reads with A:", carry)