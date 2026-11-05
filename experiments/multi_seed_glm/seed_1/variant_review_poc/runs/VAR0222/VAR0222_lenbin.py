#!/usr/bin/env python
"""VAR0222 check #4: length distribution of all reads at the locus; alt rate by length bin;
BQ profile of short vs long reads."""
import sys, json
from collections import Counter, defaultdict
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

POS0 = 183067823
bam = bam_access.open_tumor()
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
        ql = aln.query_length or len(aln.query_sequence)
        rows.append(dict(base=aln.query_sequence[q].upper(),
                         bq=int(aln.query_qualities[q]) if aln.query_qualities is not None else None,
                         qlen=ql, qpos=q, rev=aln.is_reverse, dup=aln.is_duplicate,
                         mapq=aln.mapping_quality, start=int(aln.reference_start),
                         mean_bq=None))
# mean BQ per read (cheap: re-fetch qualities)
by_name = {}
for r in rows:
    by_name.setdefault(r["qlen"], 0)
print("qlen distribution at locus (primary reads incl dup):")
lens = Counter(r["qlen"] for r in rows if not r["dup"])
print(sorted(lens.items()))
alt = [r for r in rows if r["base"] == "T"]
print("alt reads qlen:", sorted(r["qlen"] for r in alt))
print("dup reads base/qlen:", [(r["base"], r["qlen"]) for r in rows if r["dup"]])
print("strand x length for non-alt ref reads:", Counter(("rev" if r["rev"] else "fwd") for r in rows if r["base"] == "G"))
# strand composition BY LENGTH among all non-dup reads
by_len = defaultdict(Counter)
for r in rows:
    if r["dup"]:
        continue
    b = "ALT" if r["base"] == "T" else "G"
    by_len["<=60" if r["qlen"] <= 60 else ">60"][b] += 1
print("base by length bin:", dict(by_len))
bam.close()