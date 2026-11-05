#!/usr/bin/env python
"""Co-occurrence: for each read spanning both 17903631 and 17903638, tabulate
(base@17903631, base@17903638, strand) cohorts + the extra mismatches each cohort has
at other positions in the 8bp window 17903630..17903640."""
import sys
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

def walk(aln):
    ref0 = aln.reference_start; i = 0
    for op, ln in aln.cigartuples:
        if op in (4, 5):
            i += ln
        elif op in (2, 3):
            ref0 += ln
        else:
            for _ in range(ln):
                yield (ref0, aln.query_sequence[i].upper(),
                       int(aln.query_qualities[i]) if aln.query_qualities else -1)
                i += 1; ref0 += 1

def run(label, opener):
    bam = opener()
    print("="*22, label, "="*22)
    cohorts = defaultdict(list)   # (b31, b38, strand) -> list of (start, cigar, extra_mm_in_window)
    for aln in bam.fetch("chr17", 17903624, 17903648):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        d = {}
        for ref0, b, bq in walk(aln):
            if (ref0 + 1) >= 17903630 and (ref0 + 1) <= 17903640:
                d[ref0 + 1] = (b, bq, aln)
        if 17903631 not in d or 17903638 not in d:
            continue
        strand = "R" if aln.is_reverse else "F"
        key = (d[17903631][0], d[17903638][0], strand)
        extra = [(p, obs, bq) for p, (obs, bq, _) in sorted(d.items())
                 if p not in (17903631, 17903638)]
        cohorts[key].append((aln.reference_start + 1, aln.cigarstring,
                             int(aln.mapping_quality), d[17903638][1], extra))
    for key in sorted(cohorts, key=str):
        g = cohorts[key]
        print(f"  cohort base@31={key[0]} base@38={key[1]} strand={key[2]}: n={len(g)}")
        for st, cg, mq, bq, extra in sorted(g):
            print(f"    start={st} cigar={cg} MQ={mq} bq@38={bq} other-window-mm={extra}")
    bam.close()

run("tumor", bam_access.open_tumor)
run("normal", bam_access.open_normal)
