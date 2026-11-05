#!/usr/bin/env python
"""VAR0031 controls: R1/R2 split of ALL reads at locus, indels near locus in
overlapping reads, and local sequence context from consensus of ref reads."""
import sys, statistics as st
from collections import Counter

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr2", 73231720, "C", "G"
POS0 = POS1 - 1


def r12_split(bam, label):
    r1 = r2 = 0
    bases_by_r = {"R1": Counter(), "R2": Counter()}
    nms_r2 = Counter()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            grp = "R1" if aln.is_read1 else ("R2" if aln.is_read2 else "?")
            if grp == "R1":
                r1 += 1
            elif grp == "R2":
                r2 += 1
                nms_r2[aln.get_tag("NM") if aln.has_tag("NM") else None] += 1
            bases_by_r[grp][b] += 1
    print(f"{label}: R1={r1} R2={r2}  R1 bases={dict(bases_by_r['R1'])}  R2 bases={dict(bases_by_r['R2'])}")
    if r1 and r2:
        tot = bases_by_r["R1"]["G"] + bases_by_r["R2"]["G"]  # etc handled in report
    return r1, r2


def indel_scan(bam, label, halfwindow=10):
    found = []
    for col in bam.pileup(CHROM, POS0 - halfwindow, POS0 + halfwindow + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if aln.cigartuples:
                for op, ln in aln.cigartuples:
                    if op in (1, 2, 3):  # I, D, N
                        found.append((aln.query_name, op, ln))
    print(f"{label}: indel/N ops in reads overlapping +/-{halfwindow}bp: "
          f"{len(found)} (I/D counts: I={sum(1 for f in found if f[1]==1)}, D={sum(1 for f in found if f[1]==2)})")


def context_seq(bam, label, half=25):
    cols = {}
    for col in bam.pileup(CHROM, POS0 - half, POS0 + half + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        cnt = {}
        tot = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            cnt[b] = cnt.get(b, 0) + 1
            tot += 1
        if tot:
            cols[col.reference_pos] = max(cnt, key=cnt.get)
    seq = "".join(cols.get(p, "?") for p in range(POS0 - half, POS0 + half + 1))
    print(f"{label}: locus-centered {2*half+1}bp consensus = {seq}")
    print(f"{label}: marker at locus: {[' ']*(half)}{'^'}")
    return seq


bt = bam_access.open_tumor()
bn = bam_access.open_normal()
r12_split(bt, "TUMOR ")
r12_split(bn, "NORMAL")
indel_scan(bt, "TUMOR ")
indel_scan(bn, "NORMAL")
s = context_seq(bt, "TUMOR ")
# GC/complexity of the 51bp context
c = Counter(s)
print("context composition:", dict(c), "GC%=", round((c['G'] + c['C']) / len(s) * 100, 1))
# longest homopolymer
import re
hp = re.findall(r"((.)\2{2,})", s)
print("homopolymers >=3 in context:", hp)
bt.close(); bn.close()