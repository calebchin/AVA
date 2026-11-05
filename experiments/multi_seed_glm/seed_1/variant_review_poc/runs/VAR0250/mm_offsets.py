#!/usr/bin/env python
"""Full-read mismatch-offset analysis for VAR0250 alt reads vs ref-read background."""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr14", 22192342 - 1
REF, ALT = "A", "C"

def full_mm(aln):
    out = []
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except TypeError:
        return out
    for q, r, rb in pairs:
        if q is None or r is None or rb is None:
            continue
        if aln.query_sequence[q].upper() != rb.upper():
            out.append(r - int(aln.reference_start))
    return out

bam = bam_access.open_tumor()
alt_mm, ref_mm = [], []
for a in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
    if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
        continue
    if not (a.reference_start <= POS0 < (a.reference_end or 0)):
        continue
    qpos = None
    for q, r in a.get_aligned_pairs():
        if r == POS0 and q is not None:
            qpos = q; break
    if qpos is None or not a.query_sequence:
        continue
    b = a.query_sequence[qpos].upper()
    mm = full_mm(a)
    tgt = alt_mm if b == ALT else (ref_mm if b == REF else [])
    tgt.append(dict(base=b, start=int(a.reference_start), nm=(a.get_tag("NM") if a.has_tag("NM") else None),
                    mm_offsets=mm))
bam.close()

print("ALT reads full-read mismatch offsets:")
for r in alt_mm:
    print("  start", r["start"], "nm", r["nm"], "offsets", r["mm_offsets"])
cnt = collections.Counter(tuple(sorted(r["mm_offsets"])) for r in ref_mm)
print("\nREF-reads: n=%d, NM dist:" % len(ref_mm), collections.Counter(r["nm"] for r in ref_mm))
print("REF-reads top mismatch-offset patterns:", cnt.most_common(5))
print("REF reads sharing any identical offset pattern with an ALT read (excluding empty):")
alt_pats = {tuple(sorted(r["mm_offsets"])) for r in alt_mm if r["mm_offsets"]}
overlap = sum(1 for r in ref_mm if tuple(sorted(r["mm_offsets"])) in alt_pats)
print("  ", overlap, "of", len(ref_mm), " ; alt patterns:", {p: sum(1 for x in ref_mm if tuple(sorted(x["mm_offsets"])) == p) for p in alt_pats})