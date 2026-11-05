#!/usr/bin/env python
"""Extra read-level views for VAR0279 (custom, derived features only).
Changes vs shared extractor: end_dist baseline for REF reads, read lengths,
mate/fragment info from the per-read table, local sequence context, detail on
the 'other base' read in the tumor.
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr12", 115906968 - 1
REF, ALT = "A", "G"

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(name=aln.query_name, base=None, bq=None,
                       mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                       ref_start=int(aln.reference_start))
            if qpos is not None and aln.query_sequence:
                rec["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    rec["bq"] = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                rec["qlen"] = qlen
                rec["end_dist"] = min(qpos, qlen - 1 - qpos)
                rec["ref_span"] = (int(aln.reference_start) - POS0,
                                   int(aln.reference_end) - POS0 - 1)
            out.append(rec)
    return out

def summarize(label, recs):
    prim = [r for r in recs if r["base"] in ("A", "C", "G", "T")
            and not r.get("is_secondary") and not r.get("dup")]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth_r = [r for r in prim if r["base"] not in (REF, ALT)]
    print(f"== {label} ==")
    print("primary w/ base:", len(prim), "ref:", len(ref_r), "alt:", len(alt_r), "other:", len(oth_r))
    if ref_r:
        ds = sorted(r["end_dist"] for r in ref_r)
        print("REF end_dist:", ds,
              "frac<=5:", round(sum(d <= 5 for d in ds) / len(ds), 3),
              "frac<=30:", round(sum(d <= 30 for d in ds) / len(ds), 3))
        print("REF qlen set:", sorted(set(r["qlen"] for r in ref_r)))
    if alt_r:
        for r in alt_r:
            print("ALT read:", r["name"], "strand:", "+/-"[not r["is_rev"]], "bq:", r["bq"],
                  "mq:", r["mapq"], "end_dist:", r["end_dist"], "qlen:", r["qlen"],
                  "ref_start:", r["ref_start"])
        ds = [r["end_dist"] for r in alt_r]
        print("ALT end_dist:", sorted(ds), "frac<=30:", round(sum(d <= 30 for d in ds) / len(ds), 3))
        print("ALT qlen set:", sorted(set(r["qlen"] for r in alt_r)))
    for r in oth_r:
        print("OTHER read:", r)
    # alt fragment identity: names + ref_start overlap
    print()

for path_label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    with opener() as bam:
        recs = collect(bam)
        summarize(path_label, recs)

# local sequence context from a spanning read
with bam_access.open_tumor() as bam:
    for aln in bam.fetch(CHROM, POS0 - 30, POS0 + 30):
        if aln.mapping_quality >= 60 and aln.query_sequence and \
           POS0 >= aln.reference_start and POS0 < (aln.reference_end or 0):
            off = POS0 - aln.reference_start
            seq = aln.query_sequence
            print("context", seq[off - 10:off], "[", seq[off], "]", seq[off + 1:off + 11],
                  "rev:", bool(aln.is_reverse))
            break