#!/usr/bin/env python
"""Stray-A calls in flank: their BQs, and BQ distribution sanity. Tumor + normal."""
import sys, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr4", 66898924 - 1


def stray(bam, tag):
    res = {}
    for col in bam.pileup(CHROM, POS0 - 60, POS0 + 61, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        c = {}
        bq_a, bq_all = [], []
        for pr in col.pileups:
            aln = pr.alignment
            q = pr.query_position
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if q is None or aln.query_sequence is None or aln.query_qualities is None:
                continue
            b = aln.query_sequence[q].upper()
            c[b] = c.get(b, 0) + 1
            bq_all.append(int(aln.query_qualities[q]))
            if b == "A":
                bq_a.append(int(aln.query_qualities[q]))
        tot = sum(c.values())
        if sum(v for k, v in c.items() if k != "A") and c.get("A"):
            res[col.reference_pos - POS0] = dict(maj=max(c, key=c.get),
                                                 a=c["A"], total=tot,
                                                 bq_of_a=bq_a)
    agg = []
    for off, d in res.items():
        agg.extend(d["bq_of_a"])
    print(tag, "stray-A sites:", json.dumps(res))
    print(tag, "all stray-A bq -> n=%d median=%s min=%s max=%s" % (
        len(agg), st.median(agg) if agg else None,
        min(agg) if agg else None, max(agg) if agg else None))


bt = bam_access.open_tumor(); stray(bt, "TUMOR"); bt.close()
bn = bam_access.open_normal(); stray(bn, "NORMAL"); bn.close()