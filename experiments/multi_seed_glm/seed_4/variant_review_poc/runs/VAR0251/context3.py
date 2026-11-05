#!/usr/bin/env python
"""Third pass for VAR0251: estimate background end-of-read G-at-T error rate within
the local GT-repeat window in the TUMOR, matched to the observed alt-read profile
(forward strand, within 30bp of 3-prime end, BQ>=30)."""
import json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM = "chr9"
POS0 = 61533648 - 1
REF, ALT = "T", "G"

bam = bam_access.open_tumor()
# window: the GT-repeat run upstream/downstream of site (from wider context)
win_lo, win_hi = POS0 - 40, POS0 + 40

import collections
per_pos = collections.defaultdict(lambda: collections.Counter())
total_fwd_end = 0
for col in bam.pileup(CHROM, win_lo, win_hi + 1, stepper="nofilter",
                      max_depth=100000, min_base_quality=0):
    r = col.reference_pos
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        if pr.query_position is None or aln.query_sequence is None or aln.query_qualities is None:
            continue
        q = pr.query_position
        b = aln.query_sequence[q].upper()
        bq = int(aln.query_qualities[q])
        qlen = aln.query_length or len(aln.query_sequence)
        end_dist = min(q, qlen - 1 - q)
        rev = aln.is_reverse
        per_pos[r][(b, rev, end_dist <= 30, bq)] += 1

# aggregate: for each T position in window (excluding site), count G reads on forward
# reads within 30bp of end with bq>=30 -- the same profile as the candidate alt reads
results = []
for r in range(win_lo, win_hi + 1):
    c = per_pos[r]
    nT_fwd_end_hi = sum(v for (b, rev, near, bq), v in c.items() if b == "T" and not rev and near and bq >= 30)
    nG_fwd_end_hi = sum(v for (b, rev, near, bq), v in c.items() if b == "G" and not rev and near and bq >= 30)
    n_cov = sum(c.values())
    ref_expected = None
    results.append(dict(pos=r + 1, is_site=(r == POS0), coverage=n_cov,
                        fwd_end_hi_T=nT_fwd_end_hi, fwd_end_hi_G=nG_fwd_end_hi))

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0251/context3.json", "w") as fh:
    json.dump(results, fh, indent=2)

tot_T = sum(x["fwd_end_hi_T"] for x in results if not x["is_site"])
tot_G = sum(x["fwd_end_hi_G"] for x in results if not x["is_site"])
for x in results:
    print(f"{x['pos']}{('*' if x['is_site'] else ' ')} cov={x['coverage']:3d} fwdEndHiRefT={x['fwd_end_hi_T']:3d} G={x['fwd_end_hi_G']}")
print(f"\nBackground across window (excluding site): T fwd/end/BQ30 reads={tot_T}, G-at-T={tot_G}, rate={tot_G/max(tot_T,1):.4f}")