#!/usr/bin/env python
"""Extension: quantify local C>T background errors around VAR0072 window (±30 bp).
Lists every read with a non-ref base at each position where any non-ref base occurs,
with bq/strand/mapq/name; and per-read C>T mismatch counts in the window.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF = "chr7", 6135306, "C"
LO0, HI0 = POS1 - 1 - 30, POS1 + 30  # 0-based window


def refbase(bam, pos0):
    """Reference base at pos0 via the pileup consensus at high-depth sites."""
    c = collections.Counter()
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a, qp = pr.alignment, pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            c[a.query_sequence[qp].upper()] += 1
    b = c.most_common(1)
    return b[0][0] if b else None


bam = bam_access.open_tumor()
# pass 1: reference bases and non-ref counts per column
col_info = {}
for col in bam.pileup(CHROM, LO0, HI0, stepper="nofilter", max_depth=1_000_000,
                      min_base_quality=0, ignore_overlaps=False):
    p = col.reference_pos
    cnt = collections.Counter()
    for pr in col.pileups:
        a, qp = pr.alignment, pr.query_position
        if qp is None or a.query_sequence is None:
            continue
        cnt[a.query_sequence[qp].upper()] += 1
    col_info[p] = cnt

nonref_sites = []
for p, cnt in sorted(col_info.items()):
    if not cnt:
        continue
    rb = cnt.most_common(1)[0][0]
    errs = {b: v for b, v in cnt.items() if b != rb}
    if errs:
        nonref_sites.append((p, rb, errs))

print("Sites with any non-ref base in ±30bp window (tumor):")
for p, rb, errs in nonref_sites:
    print(f"  {CHROM}:{p+1} ref={rb} counts={dict(col_info[p])}")
    # list the reads behind each error call
    for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p:
            continue
        for pr in col.pileups:
            a, qp = pr.alignment, pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            b = a.query_sequence[qp].upper()
            if b != rb:
                bq = int(a.query_qualities[qp]) if a.query_qualities else None
                print(f"      read {a.query_name} {a.reference_start} strand={'-' if a.is_reverse else '+'} "
                      f"mapq={int(a.mapping_quality)} bq={bq} base={b} cigar={a.cigarstring}")
bam.close()