#!/usr/bin/env python
"""Fourth view: independence check for reads starting at the alt-read hotspot (1-based 28190232),
plus per-read detail of all locus-covering reads starting in 28190232-28190235."""
import sys, collections, json
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr1", 28190250
POS0 = POS1 - 1

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if pr.query_position is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None
            st1 = int(aln.reference_start) + 1
            if st1 in (28190232, 28190234, 28190235):
                rows.append(dict(qname=aln.query_name, base=b, bq=bq, mapq=int(aln.mapping_quality),
                                 rev=aln.is_reverse, r1=aln.is_read1, r2=aln.is_read2,
                                 start=st1, qpos=pr.query_position, qlen=aln.query_length,
                                 mate=aln.next_reference_start))
    qn = collections.Counter(r["qname"] for r in rows)
    frags = collections.defaultdict(list)
    for r in rows:
        frags[r["qname"]].append(r)
    print("=====", name, "| locus-covering reads starting in 28190232/34/35:", len(rows),
          "| distinct fragments:", len(frags))
    multi = {q: len(v) for q, v in frags.items() if len(v) > 1}
    print(" fragments with >1 covering read (overlap):", multi)
    for q, v in sorted(frags.items(), key=lambda kv: (kv[1][0]["start"], kv[1][0]["qname"])):
        for r in v:
            print("  ", r["qname"], "start", r["start"], r["base"], "bq", r["bq"], "mq", r["mapq"],
                  "rev" if r["rev"] else "fwd", "r1" if r["r1"] else "r2", "qpos", r["qpos"], "/", r["qlen"],
                  "mate", r["mate"])
    bam.close()