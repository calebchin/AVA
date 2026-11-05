#!/usr/bin/env python
""">=2 non-consensus read positions over flanking windows (single pileup iterator)."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access


def fast_scan(bam, chrom, lo0, hi0, tag):
    per_pos = collections.defaultdict(collections.Counter)
    for col in bam.pileup(chrom, lo0, hi0, stepper="nofilter", max_depth=500,
                          min_base_quality=0, ignore_overlaps=False):
        if not (lo0 <= col.reference_pos < hi0):
            continue
        cnt = per_pos[col.reference_pos]
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            q = pr.query_position
            if q is None:
                cnt["<D>"] += 1
            else:
                cnt[a.query_sequence[q].upper()] += 1
    ge1 = ge2 = ge3 = tot = 0
    big2 = []
    for p0, cnt in per_pos.items():
        tot_n = sum(cnt.values())
        if tot_n < 20:
            continue
        tot += 1
        nonref = tot_n - cnt.most_common(1)[0][1]
        if nonref >= 1:
            ge1 += 1
        if nonref >= 2:
            ge2 += 1
            big2.append((p0 + 1, cnt.most_common(1)[0][0], nonref))
        if nonref >= 3:
            ge3 += 1
    print(f"{tag}: positions_depth>=20={tot} ge1={ge1} ge2={ge2} ge3={ge3}")
    for r in sorted(big2):
        print("   ge2:", r)


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "tumor"
    opener = bam_access.open_tumor if which == "tumor" else bam_access.open_normal
    bam = opener()
    fast_scan(bam, "chr11", 64773000, 64775000, f"{which.upper()} chr11:64773001-64775000")
    bam.close()


main()