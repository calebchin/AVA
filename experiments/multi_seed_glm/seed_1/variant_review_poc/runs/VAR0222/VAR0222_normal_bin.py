#!/usr/bin/env python
"""VAR0222 check #5: normal-sample read length bins vs allele at the locus."""
import sys
from collections import Counter, defaultdict
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

POS0 = 183067823
bam = bam_access.open_normal()
rows = []
for col in bam.pileup("chr1", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        q = pr.query_position
        if q is None or not aln.query_sequence:
            continue
        rows.append(dict(base=aln.query_sequence[q].upper(),
                         bq=int(aln.query_qualities[q]) if aln.query_qualities is not None else None,
                         qlen=aln.query_length or len(aln.query_sequence), dup=aln.is_duplicate))
by_len = defaultdict(Counter)
bqs = defaultdict(list)
for r in rows:
    if r["dup"]:
        continue
    by_len["<=60" if r["qlen"] <= 60 else ">60"][r["base"]] += 1
    bqs["<=60" if r["qlen"] <= 60 else ">60"].append(r["bq"])
print("normal base by length bin:", dict(by_len))
print("normal BQ by length bin:", {k: (len(v), round(sum(v) / len(v), 1), min(v), max(v)) for k, v in bqs.items()})
print("normal qlen range:", min(r["qlen"] for r in rows), "-", max(r["qlen"] for r in rows))
bam.close()