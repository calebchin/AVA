#!/usr/bin/env python
"""Which reads carry A errors at neighboring positions; alt-read error runs; forward/reverse split."""
import os, sys
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr3", 67167174, "C", "A"
POS0 = POS1 - 1

bt = bam_access.open_tumor()

# per-read non-C observation list in +/-15bp
perread = defaultdict(list)
for p in range(POS0-15, POS0+16):
    for col in bt.pileup(CHROM, p, p+1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            if pr.query_position is None or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                continue
            a = pr.alignment
            b = a.query_sequence[pr.query_position].upper()
            q = a.query_qualities[pr.query_position] if a.query_qualities else 0
            if b != "C":
                perread[a.query_name].append((p+1, b, q, bool(a.is_duplicate), bool(a.is_reverse)))

site_alt_names = set()
for col in bt.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    for pr in col.pileups:
        if pr.query_position is None: continue
        if pr.alignment.query_sequence[pr.query_position].upper() == "A":
            site_alt_names.add(pr.alignment.query_name)

print("alt-at-site read names:", sorted(site_alt_names))
print("\nreads with non-C bases in +/-15bp window:")
for n, ev in sorted(perread.items()):
    ev_sorted = sorted(ev)
    print(f"{n}: " + "; ".join(f"{pos}:{b}@bq{q}{' DUP' if d else ''}{' REV' if r else ''}" for pos, b, q, d, r in ev_sorted))

# Forward reads specifically: count forward reads covering site and their errors
print("\n== forward reads at site: count and any non-C bases they carry in window ==")
fwd = 0; fwd_err = 0
for col in bt.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    for pr in col.pileups:
        if pr.query_position is None or pr.alignment.is_secondary or pr.alignment.is_supplementary or pr.alignment.is_duplicate: continue
        if not pr.alignment.is_reverse:
            fwd += 1
            errs = [e for e in perread.get(pr.alignment.query_name, []) if not e[3]]
            if errs:
                fwd_err += 1
                print(f"FWD {pr.alignment.query_name}: {errs}")
print(f"forward reads at site (nondup primary): {fwd}; with window errors: {fwd_err}")

# Read length & alt read end distance orientation: which end (5'/3') is near?
print("\n== alt read alignment extents ==")
for a in bt.fetch(CHROM, POS0, POS0+1):
    if a.query_name in site_alt_names:
        print(f"{a.query_name}: start={a.reference_start} end={a.reference_end} rev={a.is_reverse} len={a.query_length} cig={a.cigar}")
bt.close()