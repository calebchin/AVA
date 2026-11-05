#!/usr/bin/env python
"""VAR0031: localize D (deletion) ops within +/-20bp of the locus in tumor reads;
check whether deletion clusters create a shifted-pileup that could produce the
phantom C>G calls. Also list read lengths and D-op positions per read."""
import sys
from collections import Counter

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr2", 73231720, "C", "G"
POS0 = POS1 - 1


def scan(bam, label, half=20):
    d_positions = Counter()
    reads_with_d_near = []
    for aln in bam.fetch(CHROM, POS0 - half, POS0 + half + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_unmapped:
            continue
        if not aln.cigartuples:
            continue
        rl = aln.reference_start
        p = aln.reference_start
        for op, ln in aln.cigartuples:
            if op in (0, 2, 3, 7, 8):
                if op == 2:  # D
                    for k in range(ln):
                        dp = p + k + 1  # 1-based pos of first deleted base
                        if abs(dp - POS1) <= half:
                            d_positions[dp] += 1
                p += ln
            elif op in (1, 4):
                pass
    print(f"{label}: deletion occurrences within +/-{half}bp of locus (pos -> count):")
    for dp in sorted(d_positions):
        rel = dp - POS1
        print(f"   {dp} (locus{rel:+d}): {d_positions[dp]}")
    if not d_positions:
        print("   none")


def cigar_detail(bam, label, half=60):
    """Which reads carry deletions anywhere in their cigar, and where, plus read length."""
    rows = []
    for aln in bam.fetch(CHROM, POS0 - half, POS0 + half + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        if not aln.cigartuples or all(op == 0 for op, ln in aln.cigartuples):
            continue
        p = aln.reference_start
        ds = []
        for op, ln in aln.cigartuples:
            if op == 2:
                ds.append((p + 1, ln))
            if op in (0, 2, 3, 7, 8):
                p += ln
        rows.append((aln.query_name, int(aln.reference_start), int(aln.reference_end),
                     aln.cigarstring, int(aln.mapping_quality), aln.is_read1, ds))
    print(f"{label}: reads (fetch +/-{half}bp) with non-M cigars: {len(rows)}")
    for r in rows[:40]:
        print("   ", r)


bt = bam_access.open_tumor()
bn = bam_access.open_normal()
scan(bt, "TUMOR ")
cigar_detail(bt, "TUMOR ")
scan(bn, "NORMAL")
cigar_detail(bn, "NORMAL")
bt.close(); bn.close()