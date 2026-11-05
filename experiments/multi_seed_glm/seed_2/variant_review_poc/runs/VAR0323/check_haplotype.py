#!/usr/bin/env python
"""Exact per-column base counts at offsets -3..+3, and alt-haplotype tally."""
import sys, json
from collections import defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS0 = "chr11", 64774081 - 1

def cols_of(a):
    qs = a.query_sequence
    out = {}
    rp, qp = a.reference_start, 0
    for op, l in (a.cigartuples or []):
        if op in (0, 7, 8):
            for i in range(l):
                out[rp + i] = a.query_sequence[qp + i].upper()
            rp += l; qp += l
        elif op in (1, 4):
            qp += l
        elif op in (2, 3):
            rp += l
    return out

def run(tag):
    bam = bam_access.open_tumor() if tag == "TUMOR" else bam_access.open_normal()
    per = defaultdict(lambda: defaultdict(list))  # pos -> base -> [(bq, readname, nm)]
    for a in bam.fetch(CHROM, POS0 - 3, POS0 + 4):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        nm = int(a.get_tag("NM")) if a.has_tag("NM") else -1
        d = defaultdict(list)
        rp, qp = a.reference_start, 0
        for op, l in (a.cigartuples or []):
            if op in (0, 7, 8):
                for i in range(l):
                    d[rp + i].append(qp + i)
                rp += l; qp += l
            elif op in (1, 4):
                qp += l
            elif op in (2, 3):
                rp += l
        for p in range(POS0 - 3, POS0 + 4):
            if p in d:
                qi = d[p][0]
                b = a.query_sequence[qi].upper()
                q = a.query_qualities[qi] if a.query_qualities else None
                per[p][b].append((q, a.query_name, nm))
    bam.close()
    for p in sorted(per):
        off = p - POS0
        summ = {b: dict(n=len(v), bqs=[x[0] for x in v], nms=sorted({x[2] for x in v})) for b, v in per[p].items()}
        print(f"[{tag}] offset {off:+d}: {json.dumps(summ)}")
    # haplotype tally: reads covering both -1 and 0
    hap = defaultdict(list)
    bam2 = bam_access.open_tumor() if tag == "TUMOR" else bam_access.open_normal()
    for a in bam2.fetch(CHROM, POS0, POS0 + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        d = defaultdict(list)
        rp, qp = a.reference_start, 0
        for op, l in (a.cigartuples or []):
            if op in (0, 7, 8):
                for i in range(l):
                    d[rp + i].append(qp + i)
                rp += l; qp += l
            elif op in (1, 4):
                qp += l
            elif op in (2, 3):
                rp += l
        if POS0 - 1 in d and POS0 in d:
            b1 = a.query_sequence[d[POS0 - 1][0]].upper()
            b0 = a.query_sequence[d[POS0][0]].upper()
            q1 = a.query_qualities[d[POS0 - 1][0]] if a.query_qualities else None
            q0 = a.query_qualities[d[POS0][0]] if a.query_qualities else None
            hap[b1 + b0].append(((q1, q0), a.query_name))
    bam2.close()
    print(f"[{tag}] two-base haplotype at (-1,0) across covering reads:")
    for k, v in sorted(hap.items()):
        print(f"   {k}: n={len(v)} examples={v[:6]}")

run("TUMOR")
run("NORMAL")