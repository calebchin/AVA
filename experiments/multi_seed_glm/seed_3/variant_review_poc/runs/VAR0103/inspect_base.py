#!/usr/bin/env python
"""Direct inspection: base/BQ at chr4:66898924 for the two alt reads + neighbors."""
import sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr4", 66898924 - 1
NAMES = {"K00139:315:HKKFGBBXX:7:2120:13220:33928",
         "K00139:315:HKKFGBBXX:1:1114:17270:31203"}

bam = bam_access.open_tumor()
for aln in bam.fetch(CHROM, POS0 - 100, POS0 + 100):
    if aln.query_name not in NAMES:
        continue
    if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
        continue
    seq = aln.query_sequence
    quals = aln.query_qualities
    qpos = None
    for (rpos, qp) in aln.get_aligned_pairs(matches_only=True):
        if rpos == POS0:
            qpos = qp
            break
    base = seq[qpos].upper() if (qpos is not None and qpos < len(seq)) else None
    bq = int(quals[qpos]) if (qpos is not None and quals is not None and qpos < len(quals)) else None
    print(json := {
        "name": aln.query_name, "rev": aln.is_reverse, "r1": aln.is_read1,
        "start": aln.reference_start, "qlen": len(seq), "cigar": aln.cigarstring,
        "nm": int(aln.get_tag("NM")), "qpos": qpos, "base": base, "bq": bq,
        "md": (aln.get_tag("MD") if aln.has_tag("MD") else None)})
bam.close()