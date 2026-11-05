#!/usr/bin/env python
"""Neighborhood background-error scan +/-30bp around chr1:28190249 (0-based):
per-position non-major-allele counts in tumor and normal (primary reads only)."""
import sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS0 = 28190249
LO, HI = POS0 - 30, POS0 + 31

def scan(bam, tag):
    counts = {}  # pos -> Counter(base)
    for aln in bam.fetch("chr1", LO, HI):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        for qp, rp in aln.get_aligned_pairs():
            if rp is None or qp is None or not (LO <= rp < HI):
                continue
            counts.setdefault(rp, Counter())[aln.query_sequence[qp].upper()] += 1
    rows = []
    for p in range(LO, HI):
        c = counts.get(p, Counter())
        tot = sum(c.values())
        maj, mc = (c.most_common(1)[0] if c else (None, 0))
        minor_reads = tot - mc
        minors = {b: n for b, n in c.items() if b != maj}
        rows.append((p + 1, maj, tot, minor_reads, minors))  # 1-based pos
    # report only positions with minor alleles, plus site
    out = [dict(pos_1based=r[0], major=r[1], depth=r[2], minor_reads=r[3], minors=r[4])
           for r in rows if r[3] > 0]
    site = rows[30]
    print(f"## {tag}: positions with minor alleles in +/-30bp: {len(out)}")
    print(json.dumps(out))
    print("site:", json.dumps(dict(pos_1based=site[0], major=site[1], depth=site[2], minor_reads=site[3], minors=site[4])))

scan(bam_access.open_tumor(), "TUMOR")
scan(bam_access.open_normal(), "NORMAL")