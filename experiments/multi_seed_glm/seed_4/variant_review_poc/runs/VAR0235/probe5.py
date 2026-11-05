#!/usr/bin/env python
"""VAR0235 probe #5: strand + BQ of the non-ref reads at the three sites every
read disagrees about (11468415 A>G 1-based etc.), to test for run-level strand
bias in the tumor library."""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM = "chr12"
SITES = {"11468415A>G": 11468414, "11468601A>G": 11468600, "11468781C>T": 11468780}

for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    tab = {k: collections.Counter() for k in SITES}
    for a in bam.fetch(CHROM, 11468200, 11469000):
        if a.is_unmapped or a.cigartuples is None:
            continue
        cols = a.get_reference_positions(full_length=False)
        for k, s in SITES.items():
            if s in cols:
                b = a.query_sequence[cols.index(s)].upper()
                bq = a.query_qualities[cols.index(s)]
                tab[k][(b, "+" if not a.is_reverse else "-", bq // 10 * 10)] += 1
    print(sample, json.dumps({k: {f"{b}/{st}/bq{q}": n for (b, st, q), n in sorted(v.items())} for k, v in tab.items()}, default=str))