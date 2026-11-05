#!/usr/bin/env python
"""VAR0097 ad-hoc read-level probe (my own copy; shared scripts unmodified).

For each primary read at chr19:21636437, list positions of mismatched aligned
pairs (mismatches vs reference) so we can see whether ALT reads share a coherent
alternate haplotype (real variant) or carry scattered/end-proximal mismatches
(misalignment artifact). Also dump the local reference context via each read's
mismatch pattern and the pileup composition in a +/-10bp window.
"""
import os, sys, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS = "chr19", 21636437   # 1-based
POS0 = POS - 1

def probe(bam, label):
    print(f"===== {label} =====")
    # per-read mismatch lists over a window centered on the site
    win = 15
    reads_mm = {}
    base_cols = collections.defaultdict(collections.Counter)
    for read in bam.fetch(CHROM, POS0 - win, POS0 + win + 1):
        if read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_qcfail:
            continue
        pairs = read.get_aligned_pairs(matches_only=True)
        seq = read.query_sequence
        quals = read.query_qualities
        mm = []
        for qp, rp in pairs:
            if POS0 - win <= rp <= POS0 + win:
                base_cols[rp][seq[qp].upper()] += 1
        for qp, rp in pairs:
            ref = "N"  # we don't fetch the reference fasta; infer ref as majority base
        # mismatches vs majority column base
        for rp in range(POS0 - win, POS0 + win + 1):
            pass
    # majority per column first
    majority = {rp: c.most_common(1)[0][0] for rp, c in base_cols.items()}
    for read in bam.fetch(CHROM, POS0 - win, POS0 + win + 1):
        if read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_qcfail:
            continue
        pairs = read.get_aligned_pairs(matches_only=True)
        seq = read.query_sequence
        mm = [(rp, seq[qp].upper()) for qp, rp in pairs
              if POS0 - win <= rp <= POS0 + win and majority.get(rp) and
              seq[qp].upper() != majority[rp]]
        key = read.query_name
        is_alt_at_site = False
        site_base = None
        for qp, rp in pairs:
            if rp == POS0:
                site_base = seq[qp].upper()
        if site_base == "A":
            is_alt_at_site = True
        reads_mm.setdefault((is_alt_at_site, site_base), []).append(
            dict(name=read.query_name, rev=read.is_reverse, mapq=read.mapping_quality,
                 mm=sorted(mm)))
    for k in sorted(reads_mm, key=lambda x: (x[1] != "A", x[0])):
        group = reads_mm[k]
        print(f"-- base at site={k[1]} (alt_A={k[0]}) n={len(group)}")
        for r in group:
            print(f"   {r['name']} rev={r['rev']} MQ={r['mapq']} mismatches_in_win={r['mm']}")
    # composition per column
    print("-- window composition (rp:counts) --")
    for rp in sorted(base_cols):
        c = base_cols[rp]
        if rp in (POS0,) or sum(c.values()) != c.get(majority[rp], 0):
            tot = sum(c.values())
            print(f"   {rp + 1}: {dict(c)} (n={tot})")

bam_t = bam_access.open_tumor()
probe(bam_t, "TUMOR")
bam_t.close()
bam_n = bam_access.open_normal()
probe(bam_n, "NORMAL")
bam_n.close()