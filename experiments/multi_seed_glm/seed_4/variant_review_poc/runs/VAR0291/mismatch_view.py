#!/usr/bin/env python
"""Per-read mismatch detail for VAR0291 tumor alt reads, via fetch."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

ALT_QNAMES = {
    "K00139:315:HKKFGBBXX:3:2225:16062:37233",
    "K00139:315:HKKFGBBXX:7:2125:27603:31097",
    "K00139:315:HKKFGBBXX:1:2216:20000:12304",
    "K00139:315:HKKFGBBXX:5:2208:18001:4094",
    "K00139:315:HKKFGBBXX:3:2224:16225:13464",
}

bam = bam_access.open_tumor()
for a in bam.fetch("chr6", 64138190, 64138272):
    if a.query_name not in ALT_QNAMES or a.is_secondary or a.is_supplementary:
        continue
    mism = []
    for qp, rp, base in a.get_aligned_pairs(with_seq=True):
        if qp is None or rp is None:
            if rp is not None:
                mism.append(f"indel@{rp+1}")
            continue
        if qp >= len(a.query_sequence):
            continue
        qb = a.query_sequence[qp].upper()
        bq = int(a.query_qualities[qp])
        if qb != base.upper():  # base is lowercase ref char at mismatch positions
            mism.append(f"{base.upper()}>{qb}@{rp+1}(d{rp+1-64138235},Q{bq})")
    print(a.query_name, "cigar", a.cigarstring, "NM", a.get_tag("NM"),
          "rev" if a.is_reverse else "fwd")
    print("   ", "; ".join(mism) if mism else "no mismatches")
bam.close()