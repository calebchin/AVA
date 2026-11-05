#!/usr/bin/env python
"""VAR0222 check #3: read length / CIGAR (hard clips) / RG batch tags for alt vs ref reads."""
import os, sys, json
from collections import Counter, defaultdict
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

POS0 = 183067823
bam = bam_access.open_tumor()
alts, refs = [], []
n_ref_seen = 0
for col in bam.pileup("chr1", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        q = pr.query_position
        cig = aln.cigartuples or []
        hard = sum(l for op, l in cig if op == 5)
        soft = sum(l for op, l in cig if op == 4)
        rec = dict(qlen=(aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)),
                   cig=[(op, l) for op, l in cig], hard=hard, soft=soft,
                   rev=aln.is_reverse, dup=aln.is_duplicate, mapq=aln.mapping_quality,
                   rg=None, lb=None)
        try:
            rec["rg"] = aln.get_tag("RG")
        except KeyError:
            pass
        try:
            rec["lb"] = aln.get_tag("LB")
        except KeyError:
            pass
        if q is not None and aln.query_sequence and aln.query_sequence[q].upper() == "T":
            alts.append(rec)
        elif q is not None:
            if n_ref_seen < 12:
                refs.append(rec)
                n_ref_seen += 1
print("ALT reads (%d):" % len(alts))
for r in alts:
    print(json.dumps(r, default=str))
print("REF sample (%d):" % len(refs))
for r in refs:
    print(json.dumps(r, default=str))
bam.close()