#!/usr/bin/env python
"""Read-end / start distribution for all reads covering chr2:240185712, split
by base called at the site (tumor + normal)."""
import sys, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr2", 240185712 - 1

def scan(bam, sample):
    ends = collections.defaultdict(list)
    starts = collections.defaultdict(list)
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln, qp = pr.alignment, pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            ends[b].append(int(aln.reference_end))       # 0-based exclusive -> 1-based last covered = ref_end
            starts[b].append(int(aln.reference_start) + 1)
    for sample_key, d in (("END", ends), ("START", starts)):
        for b in sorted(d):
            v = sorted(d[b])
            n = len(v)
            if b == "A" or n > 0:
                print(f"{sample} {sample_key} {b}: n={n} min={v[0]} p10={v[n//10]} med={v[n//2]} p90={v[(9*n)//10]} max={v[-1]}")
        print()

for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    scan(bam, sample)
    bam.close()