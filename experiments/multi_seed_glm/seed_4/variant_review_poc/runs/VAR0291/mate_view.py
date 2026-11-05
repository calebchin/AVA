#!/usr/bin/env python
"""Check mates of VAR0291 tumor alt-read fragments: do forward mates cover the
locus, and what base do they carry?."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

ALT_QNAMES = [
    "K00139:315:HKKFGBBXX:3:2225:16062:37233",
    "K00139:315:HKKFGBBXX:7:2125:27603:31097",
    "K00139:315:HKKFGBBXX:1:2216:20000:12304",
    "K00139:315:HKKFGBBXX:5:2208:18001:4094",
    "K00139:315:HKKFGBBXX:3:2224:16225:13464",
]
LOCI = 64138234  # 0-based
idx = {}
bam = bam_access.open_tumor()
for a in bam.fetch("chr6", 64138190, 64138272):
    if a.query_name in ALT_QNAMES and not a.is_secondary and not a.is_supplementary:
        idx.setdefault(a.query_name, []).append(a)
for qn in ALT_QNAMES:
    for a in idx.get(qn, []):
        # what does this read carry at the locus (if it spans it)?
        carries = None
        col = a.get_aligned_pairs()
        for qp, rp in col:
            if rp == LOCI and qp is not None:
                carries = (a.query_sequence[qp], int(a.query_qualities[qp]))
        print(qn, "strand", "-" if a.is_reverse else "+", "span", a.reference_start + 1,
              a.reference_end, "cigar", a.cigarstring,
              "carries@locus", carries, "first_in_pair", a.is_read1)
bam.close()