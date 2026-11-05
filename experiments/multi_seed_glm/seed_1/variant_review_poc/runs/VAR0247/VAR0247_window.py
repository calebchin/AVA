#!/usr/bin/env python
"""Window mismatch scan for VAR0247 +/-25bp using read-consensus reference
(no reference FASTA is exposed by bam_access). Tumor, forward+reverse primary
reads separately. Flags positions with recurrent non-consensus calls."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr14", 99883204
POS0 = POS1 - 1
W0, W1 = POS0 - 25, POS0 + 26

bam = bam_access.open_tumor()
cols = {}  # refpos -> list of (base, bq, strand)
for col in bam.pileup(CHROM, W0, W1, stepper="nofilter", max_depth=1_000_000,
                      min_base_quality=0, ignore_overlaps=False):
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        qpos = pr.query_position
        if qpos is None:
            continue
        cols.setdefault(col.reference_pos + 1, []).append(
            (a.query_sequence[qpos].upper(), int(a.query_qualities[qpos]),
             "-" if a.is_reverse else "+"))

print("refpos  n  cons  noncons_H  noncons_L  detail(noncons only)")
for rp in sorted(cols):
    bqs = cols[rp]
    cnt = collections.Counter(b for b, q, s in bqs)
    cons, ncons = cnt.most_common(1)[0]
    if ncons == 0:
        continue
    hi = [b for b, q, s in bqs if b != cons and q >= 25]
    lo = [b for b, q, s in bqs if b != cons and q < 25]
    det = ", ".join(f"{b}{q}@{s}" for b, q, s in bqs if b != cons)
    print(f"{rp} n={len(bqs)} cons={cons} ncH={len(hi)} ncL={len(lo)}  {det}")