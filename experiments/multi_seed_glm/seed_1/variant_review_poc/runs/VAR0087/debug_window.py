#!/usr/bin/env python
"""VAR0087 debug: who disagrees with the modal base inside +/-30bp, per qname."""
import sys, json
SHARED = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SHARED)
import bam_access

CHROM, POS = "chr3", 75808337
POS0 = POS - 1
WIND = 30

bam = bam_access.open_tumor()
modal = {}
for col in bam.pileup(CHROM, POS0 - WIND, POS0 + WIND + 1, truncate=False,
                      stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
    tally = {}
    for pr in col.pileups:
        qpos = pr.query_position
        if qpos is None or pr.alignment.query_sequence is None:
            continue
        b = pr.alignment.query_sequence[qpos].upper()
        tally[b] = tally.get(b, 0) + 1
    if tally:
        modal[col.reference_pos] = max(tally.items(), key=lambda kv: (kv[1], kv[0]))[0]

recs = {}
for col in bam.pileup(CHROM, POS0 - WIND, POS0 + WIND + 1, truncate=False,
                      stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
    p = col.reference_pos
    m = modal.get(p)
    if m is None or p == POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        qb = aln.query_sequence[qpos].upper()
        if qb != m:
            r = recs.setdefault(aln.query_name, dict(setpos=set(), mapq=aln.mapping_quality,
                                                     rev=aln.is_reverse,
                                                     start=aln.reference_start + 1))
            r["setpos"].add((p + 1, qb, m))

site_alts = set()
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0):
    for pr in col.pileups:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        if aln.query_sequence[qpos].upper() == "A":
            site_alts.add(aln.query_name)

print("site alt qnames:", sorted(site_alts))
for q, r in sorted(recs.items(), key=lambda kv: -len(kv[1]["setpos"]))[:25]:
    flag = "ALT@site" if q in site_alts else "     "
    ps = sorted(r["setpos"])
    print(f"{flag} {q} mapq={r['mapq']} rev={r['rev']} start={r['start']} n_mm={len(ps)} mm={ps}")
bam.close()