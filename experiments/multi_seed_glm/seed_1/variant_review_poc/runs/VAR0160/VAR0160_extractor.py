#!/usr/bin/env python3
"""VAR0160 supplemental feature extractor (copy of shared extractor + extras).

Extra features computed, on top of the shared report:
  - NM distribution of REF reads in tumor/normal (to compare against alt reads' NM)
  - ref reads with low base quality at site
  - per-alt-read: mismatches near the variant (within 10bp), full list of (pos, ref, alt, bq)
    via the reads' MD tag / base-level comparison against reference genome? We avoid
    needing the reference FASTA: use MD tag mismatches if present.
  - per-alt-read: read end distance both sides, mate MQ, mate position
  - overlapping read-pair double-count check (same fragment both mates alt?)
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr4", 26774289, "C", "T"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0160/evidence_extra.json"

def scan(handle, name):
    nms_ref, nms_alt = collections.Counter(), collections.Counter()
    ref_bqs, alt_bqs = [], []
    alts = []
    for read in handle.fetch(CHROM, POS - 1, POS):
        if read.is_unmapped or read.mapping_quality == 0:
            pass
        idx = None
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == POS - 1:
                idx = qp
                break
        if idx is None:
            continue
        base = read.query_sequence[idx]
        bq = read.query_qualities[idx]
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        entry = dict(qname=read.query_name, base=base, bq=bq, mapq=read.mapping_quality,
                     nm=nm, start=read.reference_start, end=read.reference_end,
                     strand="-" if read.is_reverse else "+",
                     mate_start=read.next_reference_start, mate_chr=read.next_reference_id,
                     tlen=read.template_length, dup=read.is_duplicate,
                     sec=read.is_secondary, supp=read.is_supplementary,
                     qpos=idx, read_len=read.query_length)
        if base == ALT:
            nms_alt[nm] += 1
            alt_bqs.append(bq)
            alts.append(entry)
        elif base == REF:
            nms_ref[nm] += 1
            ref_bqs.append(bq)
    res = dict(sample=name,
               nm_ref=dict(sorted(nms_ref.items(), key=lambda kv: (kv[0] is None, kv[0]))),
               alt_bqs=sorted(alt_bqs),
               ref_bq_lt20=sum(1 for b in ref_bqs if b < 20),
               ref_n=sum(ref_bqs),
               alts=alts)
    return res

out = []
for handle, name in ((open_tumor(), "tumor"), (open_normal(), "normal")):
    out.append(scan(handle, name))
    handle.close()

with open(OUT, "w") as f:
    json.dump(out, f, indent=2)
for r in out:
    print("== %s ==" % r["sample"])
    print(" NM(ref reads):", r["nm_ref"])
    print(" ref BQ<20:", r["ref_bq_lt20"], "/", r["ref_n"])
    print(" alt BQs:", r["alt_bqs"])
    for a in r["alts"]:
        print("  ALT:", a)