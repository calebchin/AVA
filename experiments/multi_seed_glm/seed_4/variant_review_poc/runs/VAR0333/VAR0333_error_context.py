#!/usr/bin/env python
"""Error-rate context check: base composition + BQ of calls at the neighboring
positions where alt reads show BQ11 T's (84553148/150/151/154/155), for ALL primary
reads. If these are known low-quality T-error cycles, the T error rate among all
reads there will be high and the T's low-BQ. Read-only via bam_access."""
import sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS0 = 84553147 - 1
TARGETS = [84553148, 84553150, 84553151, 84553154, 84553155]

def check(bam, label):
    pos0s = {p - 1 for p in TARGETS}
    stats = {p: collections.Counter() for p in TARGETS}
    bqT = {p: [] for p in TARGETS}
    for col in bam.pileup("chr14", min(pos0s), max(pos0s) + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        p1 = col.reference_pos + 1
        if p1 not in stats:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            b = a.query_sequence[pr.query_position].upper()
            bq = a.query_qualities[pr.query_position] if a.query_qualities else None
            stats[p1][b] += 1
            if b == "T" and bq is not None:
                bqT[p1].append(bq)
    print(f"--- {label} ---")
    for p in TARGETS:
        tot = sum(stats[p].values())
        fracs = ", ".join(f"{b}:{c}({c/tot:.2%})" for b, c in stats[p].most_common())
        t_bqs = sorted(bqT[p])
        print(f"  pos {p}: {fracs}  |  T-call BQs: n={len(t_bqs)} min={t_bqs[0] if t_bqs else None} "
              f"<=20:{sum(1 for q in t_bqs if q <= 20)}")

bt = bam_access.open_tumor(); check(bt, "TUMOR"); bt.close()
bn = bam_access.open_normal(); check(bn, "NORMAL"); bn.close()