#!/usr/bin/env python
"""Sixth pass for VAR0251: start positions and lanes of reads at the site, by base/strand,
plus insert-size geometry of alt fragments."""
import json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

SITE0 = 61533648 - 1
bam = bam_access.open_tumor()
rows = []
for col in bam.pileup("chr9", SITE0, SITE0 + 1, truncate=True, stepper="nofilter",
                      max_depth=200000, min_base_quality=0):
    if col.reference_pos != SITE0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        if pr.query_position is None or aln.query_sequence is None:
            continue
        b = aln.query_sequence[pr.query_position].upper()
        q = pr.query_position
        qlen = aln.query_length or len(aln.query_sequence)
        ed = min(q, qlen - 1 - q)
        rows.append(dict(base=b, rev=aln.is_reverse, start=int(aln.reference_start),
                         mapq=int(aln.mapping_quality), insert=int(abs(aln.template_length or 0))))

alt = [r for r in rows if r["base"] == "G"]
ref = [r for r in rows if r["base"] == "T"]
print("ALT reads:")
for r in alt:
    print(f"  base={r['base']} rev={r['rev']} start={r['start']} mapq={r['mapq']} insert={r['insert']}")
fwd_ref_starts = sorted(r["start"] for r in ref if not r["rev"])
rev_ref_starts = sorted(r["start"] for r in ref if r["rev"])
print(f"forward REF starts ({len(fwd_ref_starts)}):", fwd_ref_starts)
print(f"reverse REF starts ({len(rev_ref_starts)}): min={min(rev_ref_starts) if rev_ref_starts else None} max={max(rev_ref_starts) if rev_ref_starts else None}")
fwd_ref_inserts = sorted(r["insert"] for r in ref if not r["rev"])
print("forward REF inserts:", fwd_ref_inserts)
print("alt inserts:", sorted(r["insert"] for r in alt))