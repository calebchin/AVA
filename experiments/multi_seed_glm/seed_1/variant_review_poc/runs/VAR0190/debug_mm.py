#!/usr/bin/env python
"""Debug: raw aligned-pairs check for the NM>1 alt reads + flank BQs."""
import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr8", 126623823
POS0 = POS1 - 1
ALT = "T"
TARGETS = {"27581", "19248"}  # read-name suffixes with NM=3, NM=2

bam = bam_access.open_tumor()
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        qp = pr.query_position
        if qp is None:
            continue
        base = a.query_sequence[qp].upper()
        if base != ALT:
            continue
        name = a.query_name
        print(f"\n--- {name} NM={a.get_tag('NM')} qp={qp} qlen={a.query_length} rev={a.is_reverse} "
              f"start={a.reference_start} cig={a.cigarstring}")
        # walk all pairs
        n_pairs = 0
        mismatched = []
        for rp, qp2 in a.get_aligned_pairs():
            if rp is None or qp2 is None:
                continue
            n_pairs += 1
            if qp2 >= len(a.query_sequence):
                raise RuntimeError(f"qp2={qp2} len={len(a.query_sequence)} nm={a.get_tag('NM')} cig={a.cigarstring}")
            ob = a.query_sequence[qp2].upper()
            # ref base from reference sequence if available
            if ob != "?" and rp != POS0:
                # need ref base: use header-less approach; compare via md tag
                pass
            bq = int(a.query_qualities[qp2]) if a.query_qualities else None
            if rp in (POS0 - 1, POS0 + 1):
                print(f"  flank rp={rp+1} base={ob} bq={bq}")
        print(f"  n_aligned_pairs={n_pairs}")
        md = a.get_tag("MD") if a.has_tag("MD") else None
        print(f"  MD={md}")
bam.close()