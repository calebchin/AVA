#!/usr/bin/env python
"""Debug mismatch profile for VAR0101 alt reads."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POS0 = 241193888
bt = bam_access.open_tumor()
for a in bt.fetch("chr2", POS0, POS0 + 1):
    if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or a.query_sequence is None:
        continue
    qp = None
    for rp, q in a.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            qp = q
            break
    if qp is None:
        continue
    base = a.query_sequence[qp].upper()
    tag = "ALT" if base == "T" else ("REF" if base == "C" else "OTH")
    if tag != "ALT":
        continue
    refseq = a.get_reference_sequence()
    print(f"{a.query_name} len_refseq={len(refseq) if refseq else 'None'} cigar={a.cigarstring} NM={a.get_tag('NM') if a.has_tag('NM') else 'NA'} MD={a.get_tag('MD') if a.has_tag('MD') else 'NA'}")
    pairs = a.get_aligned_pairs(matches_only=True)
    print(f"  aligned_pairs={len(pairs)}")
    mms = []
    for rp, q in pairs:
        if refseq:
            refb = refseq[rp - a.reference_start].upper()
        else:
            refb = "?"
        obs = a.query_sequence[q].upper()
        if obs != refb:
            qual = a.query_qualities
            mms.append((rp - POS0, refb, obs, int(qual[q]) if qual else None, q))
    print(f"  mismatches: {mms}")
bt.close()