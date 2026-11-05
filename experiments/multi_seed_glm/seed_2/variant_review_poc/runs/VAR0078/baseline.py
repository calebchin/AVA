#!/usr/bin/env python
"""Baseline: end-distance distribution of REF reads at the site vs ALT reads,
plus exact one-sided strand-bias p for the tumor."""
import sys, math
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
from scipy.stats import hypergeom

CHROM, POS1, REF, ALT = "chr15", 75482456, "T", "A"
POS0 = POS1 - 1

def get(bam):
    ref_d, alt_d = [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            qlen = aln.query_length or len(aln.query_sequence)
            d = min(q, qlen - 1 - q)
            if b == REF:
                ref_d.append(d)
            elif b == ALT:
                alt_d.append(d)
    return ref_d, alt_d

bt = bam_access.open_tumor()
r, a = get(bt); bt.close()
def stats(v, tag):
    v2 = sorted(v)
    n = len(v2)
    print(f"{tag}: n={n} min={v2[0]} p10={v2[int(0.1*n)]} p25={v2[int(0.25*n)]} "
          f"med={v2[n//2]} mean={sum(v2)/n:.1f} max={v2[-1]} "
          f"frac<=5={sum(1 for x in v2 if x<=5)/n:.3f} frac<=10={sum(1 for x in v2 if x<=10)/n:.3f} "
          f"frac<=30={sum(1 for x in v2 if x<=30)/n:.3f}")
stats(r, "TUMOR ref end-dist")
stats(a, "TUMOR alt end-dist")
# exact one-sided strand bias: all alt fwd
M = n_tumor = 4 + 45
K_fwd_total = 23 + 22 + 0  # we need counts; recompute quickly
# fisher one-sided with table [[4,0],[23,22]]
N = 49; K = 4 + 23  # forward reads total
k = 4  # alt reads that are forward
n_alt = 4  # column total
p1 = sum(hypergeom.pmf(x, N, K, n_alt) for x in range(k, n_alt + 1))
print(f"one-sided strand-bias p (alt fwd >= 4 | 27 fwd of 49): {p1:.4f}")