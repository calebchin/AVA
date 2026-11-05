#!/usr/bin/env python
"""VAR0299 decisive comparison: among FORWARD-strand reads at the site whose
ref-forward 3' end lies within N bp of the site (site near read end),
count T vs A, per sample. Compare with mid-read forward reads."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
from scipy.stats import fisher_exact

CHROM, POS = "chr7", 44185002
P0 = POS - 1
REF, ALT = "T", "A"


def tail_dist(aln, qpos, qlen):
    """distance (aligned-query bases) from the site to the read's 3' end
    (in original read orientation, qpos end), ignoring indels upstream"""
    qlen = aln.query_length or qlen
    return qlen - 1 - qpos  # qpos runs 0..qlen-1 in original orientation


def tally(bam, label):
    rows = []
    for col in bam.pileup(CHROM, P0, P0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != P0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            bq = aln.query_qualities[pr.query_position] if aln.query_qualities is not None else None
            fwd = not aln.is_reverse
            qpos, qlen = pr.query_position, aln.query_length
            # distance from site to ref-forward alignment right edge, in query bases:
            # forward read: 3' end = qpos end -> qlen-1-qpos
            # reverse read: ref-forward right edge = qpos 0 side -> qpos
            d3 = (qlen - 1 - qpos) if fwd else qpos
            rows.append(dict(base=b, bq=bq, fwd=fwd, d3=d3, d3_min=None))
    for thr in (10, 12, 15, 20):
        sel = [r for r in rows if r["fwd"] and r["d3"] <= thr]
        t = sum(1 for r in sel if r["base"] == REF)
        a = sum(1 for r in sel if r["base"] == ALT)
        hi_a = sum(1 for r in sel if r["base"] == ALT and r["bq"] and r["bq"] >= 20)
        print(f"{label}: forward reads with site <= {thr}bp from ref-forward 3' end: "
              f"T={t} A={a} (A with BQ>=20: {hi_a}) of n={len(sel)}")
    sel_mid = [r for r in rows if r["fwd"] and r["d3"] > 20]
    t = sum(1 for r in sel_mid if r["base"] == REF)
    a = sum(1 for r in sel_mid if r["base"] == ALT)
    print(f"{label}: forward reads with site >20bp from 3' end: T={t} A={a} of n={len(sel_mid)}")
    # reverse-strand equivalent
    sel = [r for r in rows if not r["fwd"]]
    t = sum(1 for r in sel if r["base"] == REF)
    a = sum(1 for r in sel if r["base"] == ALT)
    print(f"{label}: reverse-strand reads total: T={t} A={a} of n={len(sel)}")


for opener, lab in ((bam_access.open_tumor, "TUMOR"), (bam_access.open_normal, "NORMAL")):
    b = opener()
    tally(b, lab)
    b.close()