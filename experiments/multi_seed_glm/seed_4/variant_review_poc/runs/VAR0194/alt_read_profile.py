#!/usr/bin/env python
"""VAR0194 follow-up: full mismatch profile of the lone alt read + attribution
of every one-read mismatch in +/-100bp to read names. Read-only via bam_access."""
import json, sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0, POS1 = "chr6", 152157932, 152157933
ALT_NAME = "K00139:315:HKKFGBBXX:1:2227:6237:27915"
FLANK = 100


def consensus(bam, lo, hi):
    cols = {}
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=500, min_base_quality=0):
        c = {}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate: continue
            if a.mapping_quality < 30 or pr.query_position is None: continue
            q = a.query_qualities
            if q is None or int(q[pr.query_position]) < 20: continue
            b = a.query_sequence[pr.query_position].upper()
            c[b] = c.get(b, 0) + 1
        if c: cols[col.reference_pos] = max(c, key=c.get)
    return cols


bt = bam_access.open_tumor()
refseq = consensus(bt, POS0 - FLANK, POS0 + FLANK + 1)

# full mismatch/indel profile of the alt read over its entire aligned span
rep = {"alt_read_full_profile": None, "mismatch_attribution": {}}
for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.query_name == ALT_NAME:
            mm, ind = [], []
            for rp, qp in a.get_aligned_pairs():
                if rp is not None and qp is None:
                    ind.append(dict(refpos=rp + 1, type="deletion" if a.is_reverse is not None else "cigar_skip"))
                elif rp is None and qp is not None:
                    ind.append(dict(readpos=qp, type="insertion"))
                elif rp is not None and qp is not None and rp in refseq:
                    b = a.query_sequence[qp].upper()
                    if b != refseq[rp]:
                        mm.append(dict(refpos=rp + 1, ref=refseq[rp], read=b,
                                       bq=int(a.query_qualities[qp]) if a.query_qualities else None,
                                       dist_from_candidate=rp - POS0))
            rep["alt_read_full_profile"] = dict(
                read_span=f"{a.reference_start + 1}-{a.reference_end}",
                length=a.query_length, nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                point_mismatches=mm, indels_or_skips=ind)

# attribute every non-consensus base (BQ>=20, MQ>=30) in +/-FLANK to read names
for col in bt.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, stepper="nofilter",
                     max_depth=3000, min_base_quality=0):
    rp = col.reference_pos
    if rp not in refseq:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate: continue
        if a.mapping_quality < 30 or pr.query_position is None: continue
        q = a.query_qualities
        if q is None or int(q[pr.query_position]) < 20: continue
        b = a.query_sequence[pr.query_position].upper()
        if b != refseq[rp]:
            rep["mismatch_attribution"].setdefault(rp + 1, []).append(
                dict(read=a.query_name, alt_caller_read=bool(a.query_name == ALT_NAME),
                     ref=refseq[rp], alt=b, read_start=a.reference_start + 1))
bt.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0194/alt_read_profile.json", "w") as fh:
    json.dump(rep, fh, indent=2)
print(json.dumps(rep, indent=2))