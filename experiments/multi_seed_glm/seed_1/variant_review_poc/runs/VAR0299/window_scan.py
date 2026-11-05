#!/usr/bin/env python
"""VAR0299 custom view: per-column base counts across a +/-35bp window in
tumor AND normal, to see whether non-consensus A bases are isolated to the
center or recur across the repeat-adjacent region (systematic-error test)."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr7", 44185002
P0 = POS - 1


def scan(bam, label):
    counts = {}
    for off in range(-35, 36):
        p = P0 + off
        c = collections.Counter()
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0,
                              ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                if pr.query_position is None:
                    c["-"] += 1
                    continue
                b = aln.query_sequence[pr.query_position].upper()
                bq = aln.query_qualities[pr.query_position] if aln.query_qualities is not None else None
                key = b if (bq is None or bq >= 20) else b.lower()
                c[key] += 1
        counts[off] = dict(c)
    print(f"== {label} ==")
    for off in range(-35, 36):
        c = collections.Counter(counts[off])
        n = sum(v for k, v in c.items() if k != "-")
        if not n:
            print(f"{off:+4d}: no coverage")
            continue
        top2 = ", ".join(f"{k}:{v}" for k, v in c.most_common(4))
        # consensus = most common
        cons, cn = c.most_common(1)[0]
        noncons = n - cn
        # count of A specifically (uppercase = BQ>=20)
        a_uc = c.get("A", 0) + c.get("a", 0)
        print(f"{off:+4d}: n={n:3d} cons={cons}({cn}) nonconsBQ20+={noncons} | {top2}")
    return counts


for opener, lab in ((bam_access.open_tumor, "TUMOR"), (bam_access.open_normal, "NORMAL")):
    b = opener()
    scan(b, lab)
    b.close()