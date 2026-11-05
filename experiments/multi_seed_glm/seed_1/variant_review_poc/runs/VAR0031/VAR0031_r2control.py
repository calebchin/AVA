#!/usr/bin/env python
"""VAR0031: R1/R2 split and BQ of ALL non-consensus miscalls across the +/-30bp
flank (excluding the locus) vs at the locus. If flank miscalls are balanced R1/R2
while the locus's are R2-only, the R2 pattern is locus-specific; if flank miscalls
are also mostly R2, the pattern is chemistry-wide and much less informative."""
import sys, statistics as st
from collections import Counter
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

POS0 = 73231719
NONCONS = []  # (sample, pos, base, bq, mq, read, rev, softclip, start)


def scan(bam, label, half=30):
    out = list(NONCONS)
    for col in bam.pileup("chr2", POS0 - half, POS0 + half + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        if p == POS0:
            continue
        cnt = {}
        entries = []
        tot = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            cnt[b] = cnt.get(b, 0) + 1
            tot += 1
            entries.append((b, pr, aln))
        if tot < 5:
            continue
        cons = max(cnt, key=cnt.get)
        for b, pr, aln in entries:
            if b == cons:
                continue
            bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None
            NONCONS.append((label, p + 1, b, bq, int(aln.mapping_quality),
                            ("R1" if aln.is_read1 else "R2" if aln.is_read2 else "?"),
                            bool(aln.is_reverse),
                            sum(l for op, l in (aln.cigartuples or []) if op == 4),
                            int(aln.reference_start), aln.query_name))


def locus(bam, label, half=30):
    rows = []
    for col in bam.pileup("chr2", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        cnt = {}
        entries = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            cnt[b] = cnt.get(b, 0) + 1
            entries.append((b, pr, aln))
        cons = max(cnt, key=cnt.get)
        for b, pr, aln in entries:
            if b == cons:
                continue
            bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None
            rows.append((label, 73231720, b, bq, int(aln.mapping_quality),
                         ("R1" if aln.is_read1 else "R2" if aln.is_read2 else "?"),
                         bool(aln.is_reverse),
                         sum(l for op, l in (aln.cigartuples or []) if op == 4),
                         int(aln.reference_start), aln.query_name))
    return rows


bt = bam_access.open_tumor()
bn = bam_access.open_normal()
loc_rows = locus(bt, "T") + locus(bn, "N")
scan(bt, "T")
scan(bn, "N")
bt.close(); bn.close()

print("LOCUS non-cons reads (all samples):")
for r in loc_rows:
    print("   ", r)
print("\nFLANK miscalls (excluding locus):")
print(" total:", len(NONCONS))
print(" by sample/read-number:", Counter((r[0], r[5]) for r in NONCONS))
print(" BQ stats by read-number:",
      {g: [round(st.mean([r[3] for r in NONCONS if r[5] == g]), 1),
           sorted(r[3] for r in NONCONS if r[5] == g)]
       for g in ("R1", "R2")})
print(" by sample:", Counter(r[0] for r in NONCONS))
print(" R2 fraction flank:",
      round(sum(1 for r in NONCONS if r[5] == "R2") / max(1, len(NONCONS)), 3))
print(" R2 fraction locus:", round(sum(1 for r in loc_rows if r[5] == "R2") / len(loc_rows), 3))