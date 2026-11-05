#!/usr/bin/env python
"""Follow-up: paired-end baseline comparators for VAR0263. Single-pileup only (fast).
Adds: proper-pair fraction + insert-size distribution for REF vs ALT reads in tumor,
and strand balance of ref reads at a few nearby positions (context). No labels."""
import json, sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 90695175, "T", "G"
POS0 = POS1 - 1

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            tlen = a.template_length if a.template_length is not None else None
            out.append(dict(base=a.query_sequence[qp].upper(), rev=bool(a.is_reverse),
                            mq=int(a.mapping_quality), proper=bool(a.is_proper_pair), tlen=tlen))
    return out

rep = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rs = collect(bam)
    bam.close()
    ref_r = [r for r in rs if r["base"] == REF]
    alt_r = [r for r in rs if r["base"] == ALT]
    rep[tag] = dict(
        depth=len([r for r in rs if r["base"] in (REF, ALT)]),
        ref_n=len(ref_r), ref_proper=sum(1 for r in ref_r if r["proper"]),
        ref_strand=Counter("+" if not r["rev"] else "-" for r in ref_r),
        ref_abs_tlen=sorted(abs(r["tlen"]) for r in ref_r if r["tlen"]),
        alt=[dict(rev=r["rev"], mq=r["mq"], proper=r["proper"], tlen=r["tlen"]) for r in alt_r],
    )
print(json.dumps(rep, indent=2, default=str))