#!/usr/bin/env python
"""VAR0209: end-distance profile + local error context for all reads at the locus."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr22", 31051727
POS0 = POS1 - 1

def profile(bam, tag):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            seq, quals = aln.query_sequence, aln.query_qualities
            if seq is None:
                continue
            qi = pr.query_position
            qlen = aln.query_length or len(seq)
            ed = min(qi, qlen - 1 - qi)
            rows.append((aln.query_name, seq[qi].upper(), int(quals[qi]) if quals else -1,
                         aln.mapping_quality, ed, qi, qlen, bool(aln.is_reverse)))
    from collections import Counter
    bases = Counter(r[1] for r in rows)
    nearend = [r for r in rows if r[4] <= 5]
    ne_bases = Counter(r[1] for r in nearend)
    ne_cycle = sorted((r[4], r[1], r[2]) for r in nearend)
    print(f"=== {tag}: n_primary_obs={len(rows)} bases={dict(bases)}")
    print(f"  reads within 5bp of a read end: n={len(nearend)} bases={dict(ne_bases)}")
    for ed, b, bq in ne_cycle:
        print(f"    end_dist={ed} base={b} bq={bq}")
    revs = sum(1 for r in rows if r[7])
    print(f"  strand f/r = {len(rows)-revs}/{revs}")
    bam and None

for bam, tag in ((bam_access.open_tumor(), "TUMOR"), (bam_access.open_normal(), "NORMAL")):
    profile(bam, tag)
    bam.close()