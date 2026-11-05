#!/usr/bin/env python
"""Background error-rate analysis for VAR0305 context (tumor + normal), damage-signature aware."""
import sys, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr7", 150404179
POS0 = POS - 1

def analyze(bam, tag, halfw):
    # total per-reference-position base counts
    stats = []
    print(f"=== {tag}: window +/-{halfw}bp ===")
    by_type_tot = collections.Counter()      # reference-base -> total nonconsensus read-bases
    by_type = collections.Counter()          # "ref>obs" counts (forward orientation)
    by_type_ont = collections.Counter()      # same, split by read strand: (ref>obs, isrev)
    by_type_hi = collections.Counter()       # nonconsensus with BQ>=20
    total_pos = 0
    maxerr = 0
    err_at_site = None
    for col in bam.pileup(CHROM, POS0 - halfw, POS0 + halfw + 1, truncate=False, stepper="nofilter",
                          max_depth=2000, min_base_quality=0, ignore_overlaps=False):
        counts = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None or qpos >= len(a.query_sequence):
                continue
            counts[(a.query_sequence[qpos].upper(), bool(a.is_reverse))] += 1
        maj, majn = counts.most_common(1)[0][0][0], sum(v for (b, r), v in counts.items() if b == counts.most_common(1)[0][0][0])
        majb = counts.most_common(1)[0][0][0]
        tot = sum(counts.values())
        if not tot:
            continue
        nonc = []
        for (b, r), v in counts.items():
            if b != majb:
                nonc += [(b, r, v)]
        # approximate split by strand for maj
        tot_rev_maj = sum(v for (b, r), v in counts.items() if b == majb and r)
        for b, r, v in nonc:
            by_type[majb + ">" + b] += v
            by_type[majb + ">" + b + ("_rev" if r else "_fwd")] += v
            # BQ>20 approximation not tracked here; skip
        n_nonc = tot - majn
        total_pos += 1
        maxerr = max(maxerr, n_nonc / tot)
        if col.reference_pos == POS0:
            err_at_site = dict(maj=majb, alt=counts.get(("A", True), 0) + counts.get(("A", False), 0),
                               alt_rev=counts.get(("A", True), 0), alt_fwd=counts.get(("A", False), 0),
                               tot=tot)
        stats.append((n_nonc / tot, n_nonc))
    errs = [s for s, _ in stats]
    noncs = [n for _, n in stats]
    import collections as c2
    print(f"positions covered: {total_pos}, mean depth {sum(v for v in []) or ''}")
    print(f"site: {err_at_site}")
    print(f"per-position nonconsensus rate: mean {st.mean(errs):.5f}, median {st.median(errs):.5f}, max {max(errs):.4f}")
    print(f"positions with >=2 nonconsensus reads: {sum(1 for n in noncs if n >= 2)}/{total_pos} ({sum(1 for n in noncs if n >= 2)/total_pos:.3f})")
    print(f"positions with >=3 nonconsensus reads: {sum(1 for n in noncs if n >= 3)}/{total_pos} ({sum(1 for n in noncs if n >= 3)/total_pos:.3f})")
    print("nonconsensus spectra by ref>obs:", dict(by_type.most_common()))
    print("by strand:", dict(by_type.most_common(20)))

def main():
    try:
        halfw = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    except ValueError:
        halfw = 200
    bt = bam_access.open_tumor()
    analyze(bt, "tumor", halfw)
    bt.close()
    bn = bam_access.open_normal()
    analyze(bn, "normal", halfw)
    bn.close()

main()