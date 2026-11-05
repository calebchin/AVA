#!/usr/bin/env python
"""Fifth view: mate-read check for alt-supporting reads whose mate starts near the locus,
plus base of every read (any start) covering chr1:28190250 at read offset <=2 (5' end) —
tests a '5'-terminal error' hypothesis for reads starting near the locus."""
import sys, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr1", 28190250
POS0 = POS1 - 1

MATES = {
    "tumor": ["K00139:315:HKKFGBBXX:3:1208:20782:19248"],
    "normal": ["K00139:316:HKKGKBBXX:3:1212:30638:33541", "K00139:316:HKKGKBBXX:1:2112:22030:19442"],
}

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # all reads (any start) that cover the locus, 1-based start >= 28190225
    print("=====", name)
    seen = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            b = aln.query_sequence[pr.query_position].upper() if pr.query_position is not None else None
            bq = int(aln.query_qualities[pr.query_position]) if (pr.query_position is not None and aln.query_qualities) else None
            st1 = int(aln.reference_start) + 1
            qp = pr.query_position
            seen[aln.query_name] = dict(base=b, bq=bq, start=st1, qpos=qp, rev=aln.is_reverse,
                                        mq=int(aln.mapping_quality), dup=aln.is_duplicate)
    alt_mates = collections.Counter()
    for st in range(28190225, 28190251):
        pass
    # reads starting >= 28190225 (close 5' start): base at locus and offset
    near = [(qn, r) for qn, r in seen.items() if r["start"] >= 28190225]
    print(" reads covering locus with start >= 28190225:", len(near))
    for qn, r in sorted(near, key=lambda kv: (kv[1]["start"], kv[0])):
        print("   ", qn, "start", r["start"], r["base"], "bq", r["bq"], "mq", r["mq"],
              "rev" if r["rev"] else "fwd", "dup" if r["dup"] else "", "qpos", r["qpos"])
    # mate lookup for the named alt fragments
    for qn in MATES[name]:
        for aln in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
            if aln.query_name == qn:
                print("   FRAGMENT", qn, "read:", "start0", aln.reference_start, "rev", aln.is_reverse,
                      "read1" if aln.is_read1 else "read2", "mate_start0", aln.next_reference_start)
    bam.close()