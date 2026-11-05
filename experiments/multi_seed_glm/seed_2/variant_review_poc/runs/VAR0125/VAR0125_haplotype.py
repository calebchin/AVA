#!/usr/bin/env python
"""What base do the 5 ALT reads carry at the upstream mismatch position 155025113?
And do they differ from the ref-consensus C there -> dinucleotide context check."""
import sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr6", 155025113, "C", "T"

def main():
    bt = bam_access.open_tumor()
    alt_113, ref_113 = Counter(), Counter()
    table = []
    for a in bt.fetch(CHROM, POS0 - 300, POS0 + 300):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        b2q = {rp: qp for qp, rp in a.get_aligned_pairs(matches_only=True)}
        if POS0 not in b2q or (POS0 + 1) not in b2q:
            continue
        b114 = a.query_sequence[b2q[POS0 + 1]].upper()
        q113 = a.query_qualities[b2q[POS0]] if a.query_qualities else None
        base113 = a.query_sequence[b2q[POS0]].upper()
        row = dict(qname=a.query_name, base114=b114, base111=base113, bq111=q113,
                   strand=("-" if a.is_reverse else "+"),
                   mq=int(a.mapping_quality), nm=int(a.get_tag("NM")) if a.has_tag("NM") else None)
        if b114 == ALT:
            alt_113[base113] += 1
            table.append(row)
        elif b114 == REF:
            ref_113[base113] += 1
    bt.close()
    print(json.dumps(dict(
        alt_reads_base_at_111=dict(alt_113),
        ref_reads_base_at_111=dict(ref_113),
        alt_rows=table), indent=2))

if __name__ == "__main__":
    main()