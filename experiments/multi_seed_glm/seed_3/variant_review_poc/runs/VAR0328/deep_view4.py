#!/usr/bin/env python
"""Custom view 4 for VAR0328: per-offset base composition +/-12bp, tumor vs normal."""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr8", 137228505, "C", "T"
POS0 = POS - 1

def report(name, opener):
    bam = opener()
    cols = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, POS0 - 12, POS0 + 13, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            bq = int(aln.query_qualities[qp]) if aln.query_qualities else -1
            b = aln.query_sequence[qp].upper()
            cols[col.reference_pos - POS0][b] += 1
            if bq < 20:
                cols[col.reference_pos - POS0][b + "_loq"] += 1
    print(f"--- {name} ---")
    for off in sorted(cols):
        c = cols[off]
        parts = [f"{k}:{v}" for k, v in sorted(c.items())]
        print(f"off={off:+d}: total_reads={sum(v for k, v in c.items() if not k.endswith('_loq'))} | " + " ".join(parts))
    bam.close()

report("tumor", bam_access.open_tumor)
print()
report("normal", bam_access.open_normal)