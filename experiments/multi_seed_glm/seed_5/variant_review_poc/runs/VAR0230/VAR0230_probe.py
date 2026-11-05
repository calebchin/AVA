#!/usr/bin/env python
"""VAR0230 custom probe: fragment identity of alt reads, ref-error context,
strand-of-mate, and base-error profile near read ends."""
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr20", 13889232
POS0 = POS1 - 1

def rows(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = bq = end = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
                if a.query_qualities is not None:
                    bq = int(a.query_qualities[qpos])
                qlen = a.query_length or len(a.query_sequence)
                end = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            sc = sum(l for op, l in (a.cigartuples or []) if op == 4)
            out.append(dict(qname=a.query_name, base=base, bq=bq, mapq=int(a.mapping_quality),
                            rev=a.is_reverse, mate_rev=a.mate_is_reverse, end=end, nm=nm, sc=sc,
                            start=int(a.reference_start), is_read1=a.is_read1, is_read2=a.is_read2,
                            dup=a.is_duplicate, flag=a.flag, tlen=int(a.template_length or 0)))
    return out

t = rows(bam_access.open_tumor())
n = rows(bam_access.open_normal())

t_alt = [r for r in t if r["base"] == "C"]
t_ref = [r for r in t if r["base"] and r["base"] != "C"]
print("== TUMOR alt reads ==")
for r in sorted(t_alt, key=lambda x: (x["start"], x["qname"])):
    print(json.dumps(r))
print("\nqnames of alt reads:", sorted({r["qname"] for r in t_alt}))
print("distinct starts:", sorted({r["start"] for r in t_alt}))

# how do ref reads look? strand / end distribution, other-base errors
from collections import Counter
print("\n== TUMOR ref/other: any non-T bases? ==")
print(Counter(r["base"] for r in t))
print("ref reads that are rev:", sum(r["rev"] for r in t_ref), "fwd:", sum(not r["rev"] for r in t_ref))
print("ref end_dist dist (min/median/max):", end := [r["end"] for r in t_ref if r["end"] is not None],
      min(end), st.median(end), max(end))
print("ref reads with end<=5:", sum(1 for e in end if e <= 5), "/", len(end))
print("\n== NORMAL ==")
print(Counter(r["base"] for r in n))

# mismatch burden on the overlapping-mate question: print NM + softclip for all reads starting 13889229
print("\n== all tumor reads with start in {13889229} ==")
for r in t:
    if r["start"] == 13889229:
        print(json.dumps(r))

# Reverse-strand ref reads near end: any with C at end? (end-mispairing C error context on rev reads)
rev_end5 = [r for r in t_ref if r["rev"] and r["end"] is not None and r["end"] <= 5]
print("\nrev ref reads within 5bp of end:", len(rev_end5), "of", sum(r["rev"] for r in t_ref))
fwd_end5 = [r for r in t_ref if not r["rev"] and r["end"] is not None and r["end"] <= 5]
print("fwd ref reads within 5bp of end:", len(fwd_end5), "of", sum(not r["rev"] for r in t_ref))