#!/usr/bin/env python
"""VAR0136: window mismatch scan + tumor/normal fisher. Read-only."""
import json, sys
from scipy.stats import fisher_exact, binomtest
SCRIPTS_DIR = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS_DIR)
import bam_access

CHROM, POS1, REF, ALT = "chr10", 1363721, "G", "A"
WIN = 12  # +/- around site

res = {}
for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    mism = {}
    depths = {}
    for col in bam.pileup(CHROM, POS1 - 1 - WIN, POS1 - 1 + WIN + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos + 1
        n = 0
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            b = aln.query_sequence[qpos].upper()
            counts[b] = counts.get(b, 0) + 1
        total = sum(counts.values())
        depths[p] = total
        nonref = {b: c for b, c in counts.items()}
        mism[p] = counts
    # report positions with any non-reference minority base counts
    # reference base per position unknown; use majority as ref proxy
    minority = {}
    for p, counts in mism.items():
        if not counts:
            continue
        refb = max(counts, key=counts.get)
        for b, c in counts.items():
            if b != refb:
                minority.setdefault(p, {})[b] = c
    res[sample] = dict(depths={str(k): v for k, v in sorted(depths.items())},
                       minority={str(k): v for k, v in sorted(minority.items())})
    bam.close()

# fisher tumor vs normal alt
odds, p = fisher_exact([[4, 20], [0, 36]])
# binomial: probability of >/=4 alt reads if vaf = normal upper bound
bt = binomtest(4, 24, 0.01, alternative="greater")
print("fisher tumor-vs-normal p =", round(float(p), 6))
print("P(>=4 alt in 24 | vaf=0.01) =", round(float(bt.pvalue), 6))
print(json.dumps(res, indent=1))