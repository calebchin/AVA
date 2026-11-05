#!/usr/bin/env python
"""Check mates/fragment support for the 3 alt reads at VAR0059."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

NAMES = {
    "K00139:315:HKKFGBBXX:3:2115:19036:46885",
    "K00139:315:HKKFGBBXX:3:2121:28415:20620",
    "K00139:315:HKKFGBBXX:7:1126:28801:39923",
}
SITE = 63614858  # 0-based

bt = bam_access.open_tumor()
for aln in bt.fetch("chr11", SITE - 200, SITE + 200):
    if aln.query_name not in NAMES or aln.is_secondary or aln.is_supplementary:
        continue
    mate_ref = f"{aln.next_reference_start + 1}" if aln.next_reference_start >= 0 else "NA"
    seq = aln.query_sequence or ""
    # base at site for this alignment, if covered
    base = "?"
    try:
        for qp, rp in aln.get_aligned_pairs():
            if rp == SITE and qp is not None:
                base = seq[qp]
                break
    except Exception:
        pass
    print(aln.query_name, "rev" if aln.is_reverse else "fwd",
          "start", aln.reference_start + 1, "end", aln.reference_end,
          "mate_start", mate_ref, "mate_rev", aln.mate_is_reverse,
          "tlen", aln.template_length, "mapq", aln.mapping_quality,
          "read1" if aln.is_read1 else "read2", "base_at_site", base,
          "cigar", aln.cigarstring)
bt.close()