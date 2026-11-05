#!/usr/bin/env python
"""Context + low-MQ class base composition for chr19:55767455 T>A."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POS0 = 55767454

def main():
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        lowb, highb = collections.Counter(), collections.Counter()
        ctx = collections.defaultdict(collections.Counter)
        for col in bam.pileup("chr19", POS0 - 6, POS0 + 7, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail or pr.query_position is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[pr.query_position].upper()
                ctx[col.reference_pos][b] += 1
                if col.reference_pos == POS0:
                    (lowb if aln.mapping_quality <= 27 else highb)[b] += 1
        bam.close()
        print(f"== {label} base counts at locus: MQ<=27 {dict(lowb)}  MQ>27 {dict(highb)}")
        if label == "tumor":
            cons = "".join(ctx[p].most_common(1)[0][0] for p in sorted(ctx) if ctx[p])
            print("   ctx (PO S0-6..+6):", cons, " variant col consensus:", ctx[POS0].most_common(3))

main()