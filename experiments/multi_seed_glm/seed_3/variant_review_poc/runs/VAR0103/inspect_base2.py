#!/usr/bin/env python
"""Print exact bases at chr4:66898924 for each alignment of the two alt-read names."""
import sys, json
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
    seq = aln.query_sequence or ""
    quals = aln.query_qualities
    print(json.dumps({
        "name": aln.query_name, "rev": aln.is_reverse, "start": aln.reference_start,
        "qlen": len(seq), "nm": int(aln.get_tag("NM")),
        "md": (aln.get_tag("MD") if aln.has_tag("MD") else None)}))
    # walk aligned pairs and print every one within 3bp of POS0
    near = []
    for (rpos, qp) in aln.get_aligned_pairs():
        if rpos is not None and POS0 - 3 <= rpos <= POS0 + 3:
            b = seq[qp].upper() if (qp is not None and qp < len(seq)) else None
            bbq = int(quals[qp]) if (qp is not None and quals is not None and qp < len(quals)) else None
            near.append([rpos - POS0, qp, b, bbq])
    print("  near POS0 (off, qpos, base, bq):", near)
    try:
        print("  get_forward_sequence base at locus:", end=" ")
        fwd = aln.get_forward_sequence()
        print(fwd is not None)
    except Exception as e:
        print("  forward-seq err:", e)
    if seq:
        print("  seq[-6:] =", seq[max(0, len(seq)-6):], " qpos_guess=68 base=", seq[68] if len(seq) > 68 else None)
bam.close()