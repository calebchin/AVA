#!/usr/bin/env python
"""Probe 6: mate/fragment evidence for VAR0237 alt reads + strand census of divergent pop."""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr20", 29359344
bam = bam_access.open_tumor()
alts = []
for a in bam.fetch(CHROM, POS0 - 2, POS0 + 3):
    if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
        continue
    if a.query_name is None or a.query_sequence is None:
        continue
    # base at pos
    b0 = None
    for qp, p in a.get_aligned_pairs(matches_only=True):
        if p == POS0:
            b0 = a.query_sequence[qp].upper()
            break
    if b0 != "T":
        continue
    rec = dict(name=a.query_name, flag=a.flag, mapq=a.mapping_quality, tlen=a.template_length,
               start=a.reference_start, mate_ref=a.next_reference_id,
               mate_pos=a.next_reference_start, mate_unmapped=a.mate_is_unmapped,
               mate_rev=a.mate_is_reverse, proper=a.is_proper_pair,
               sa=a.get_tag("SA") if a.has_tag("SA") else None,
               xa=a.get_tag("XA") if a.has_tag("XA") else None)
    alts.append(rec)

# mates of alt reads: mapq at mate position
mate_info = []
for r in alts:
    if r["mate_unmapped"] or r["mate_ref"] is None:
        mate_info.append(None)
        continue
    mp = r["mate_pos"]
    mq = None
    for m in bam.fetch(CHROM, mp, mp + 1):
        if m.query_name == r["name"] and int(m.mapping_quality) >= 0 and (m.reference_start == mp):
            # find the mate (other end) — by name and not same read
            if m.is_reverse != bool(r["tlen"] > 0) or True:
                mq = int(m.mapping_quality)
    mate_info.append(dict(mate_pos=mp, mate_mapq=mq))
bam.close()

out = dict(alt_mates=[dict(r, mate=m) for r, m in zip(alts, mate_info)])
# strand census at the locus (b0) and at +1, both samples
for samp in ("tumor", "normal"):
    bam = bam_access.open_tumor() if samp == "tumor" else bam_access.open_normal()
    cen = collections.defaultdict(collections.Counter)
    for a in bam.fetch(CHROM, POS0 - 2, POS0 + 3):
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        b0 = b1 = None
        for qp, p in a.get_aligned_pairs(matches_only=True):
            if p == POS0:
                b0 = a.query_sequence[qp].upper()
            elif p == POS0 + 1:
                b1 = a.query_sequence[qp].upper()
        if b0 is None:
            continue
        cen[b0][("rev" if a.is_reverse else "fwd")] += 1
        cen[(b0, "b1=" + str(b1))][("rev" if a.is_reverse else "fwd")] += 1
    bam.close()
    out[samp + "_strand_census"] = {str(k): dict(v) for k, v in cen.items()}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0237/probe6_out.json", "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps(out, indent=1))