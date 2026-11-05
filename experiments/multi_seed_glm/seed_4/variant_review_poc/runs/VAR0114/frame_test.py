#!/usr/bin/env python
"""Frame verification: for unanimous-ref NORMAL reads at the locus, print stored base
and with_seq ref base for fwd and rev reads so the convention is settled empirically."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

LOCUS = 80705451  # 0-based for 80705452
bn = bam_access.open_normal()
shown_f = shown_r = 0
for col in bn.pileup("chr13", LOCUS, LOCUS + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != LOCUS:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        qp = pr.query_position
        if qp is None:
            continue
        stored = aln.query_sequence[qp].upper()
        ref_s = None
        for qp2, rp, s in aln.get_aligned_pairs(with_seq=True):
            if rp == LOCUS:
                ref_s = s.upper() if s else None
                break
        tag = "rev" if aln.is_reverse else "fwd"
        if (tag == "fwd" and shown_f < 3) or (tag == "rev" and shown_r < 3):
            print(f"  {tag} stored={stored} with_seq_ref={ref_s} refseq_from_pairs={'yes' if ref_s=='C' else 'NO'}")
            if tag == "fwd":
                shown_f += 1
            else:
                shown_r += 1
bn.close()