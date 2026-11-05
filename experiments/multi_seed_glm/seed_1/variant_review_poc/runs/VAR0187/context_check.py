#!/usr/bin/env python
"""VAR0187 extra read-level context, computed in my own working dir.
Uses the shared bam_access helper by absolute path only.
"""
import os, sys, collections, statistics as st

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
from bam_access import open_tumor, open_normal  # noqa: E402
import pysam  # noqa: E402


def window_profile(bam, chrom, center0, half=10):
    """Per-position nonref base counts and miscall stats across a window."""
    out = {}
    for col in bam.pileup(chrom, center0 - half, center0 + half + 1,
                          min_base_quality=0, max_depth=1_000_000,
                          stepper="nofilter"):
        p = col.reference_pos
        counts = collections.Counter()
        bqs = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            b = aln.query_sequence[qp].upper()
            counts[b] += 1
            if b != "G":
                try:
                    bqs.append(int(aln.query_qualities[qp]))
                except (TypeError, KeyError):
                    pass
        total = sum(counts.values())
        nonref = total - counts.get("G", 0)
        out[p] = dict(total=total, g=counts.get("G", 0), nonref=nonref,
                      nonref_bases=dict(counts),
                      nonref_bq=(round(st.median(bqs), 1) if bqs else None))
    return out


for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    prof = window_profile(bam, "chr3", 58202096 - 1)
    rows = []
    for p in sorted(prof):
        d = prof[p]
        if d["nonref"]:
            rows.append(f"  pos1={p+1} total={d['total']} nonref={d['nonref']} "
                        f"bases={d['nonref_bases']} medBQ_of_nonref={d['nonref_bq']}")
    print(f"{name}: window 58202086-58202106, positions with non-ref calls "
          f"({len(rows)} of {len(prof)}):")
    print("\n".join(rows) if rows else "  none")
    bam.close()