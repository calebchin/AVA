#!/usr/bin/env python
"""VAR0085 clean local-window pileup: base counts (aggregated) at 39329705-39329735
for tumor and normal, fresh handle per loop."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM = "chr10"
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    counts = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, 39329704, 39329735, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            counts[p1][b] += 1
            counts[p1][(b, "bqmin")] = 1 if (b, "bqmin") not in counts[p1] else counts[p1][(b, "bqmin")]
    bam.close()
    print(f"== {tag}")
    for p in sorted(counts):
        plain = {k: v for k, v in counts[p].items() if isinstance(k, str)}
        print(f"  chr10:{p} depth={sum(counts[p].values())} counts={dict(sorted(plain.items()))}")