#!/usr/bin/env python
"""Custom v4: region-wide mismatch scan across chr1:12700613-12700638 in tumor
and normal. If the candidate sits in a cluster of extra low-VAF mismatches
(damage/oxoG/misalignment region), that is an artifact signature. Also reports
per-position BQ stats for ref reads to contextualize the alt-read low-BQ flanks."""
import sys, json
from collections import defaultdict, Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr1", 12700623
POS0 = POS1 - 1
LO, HI = POS0 - 15, POS0 + 15   # inclusive
REFWIN = {-15:'A',-14:'T',-13:'T',-12:'T',-11:'T',-10:'T',-9:'G',-8:'T',-7:'A',
          -6:'T',-5:'T',-4:'T',-3:'T',-2:'T',-1:'T',0:'G',1:'T',2:'A',3:'G',4:'A',
          5:'G',6:'A',7:'C',8:'G',9:'G',10:'G',11:'G',12:'A',13:'T',14:'T',15:'T'}

def refmap(aln):
    ref2q = {}
    rp, qp = aln.reference_start, 0
    for op, l in (aln.cigartuples or []):
        if op in (0, 7, 8):
            for k in range(l):
                ref2q[rp + k] = qp + k
            rp += l; qp += l
        elif op == 1:
            qp += l
        elif op in (2, 3):
            rp += l
        elif op == 4:
            qp += l
    return ref2q

def scan(bam, label):
    per_pos = {d: defaultdict(list) for d in range(-15, 16)}
    qstats = {d: [] for d in range(-15, 16)}
    for aln in bam.fetch(CHROM, LO, HI + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.mapping_quality < 20:
            continue
        r2q = refmap(aln)
        seq, qual = aln.query_sequence, aln.query_qualities
        for d in range(-15, 16):
            p = POS0 + d
            if p not in r2q:
                continue
            q = r2q[p]
            b = seq[q].upper()
            bq = int(qual[q]) if qual else None
            per_pos[d][b].append((bq, aln.is_reverse, aln.is_read1, aln.reference_start))
            if b == REFWIN[d]:
                qstats[d].append(bq if bq is not None else -1)
    print(f"===== {label} =====")
    print("pos(d) ref base | counts by base [n; medianBQ; fwd/rev; BQ>=20 counts]")
    for d in range(-15, 16):
        c = Counter()
        for b, lst in per_pos[d].items():
            hbq = [(t[0] or 0) for t in lst if (t[0] or 0) > 15]
            hfwd = sum(1 for t in lst if not t[1]); hrev = len(lst) - hfwd
            c[f"{b}:{len(lst)}(q>15:{len(hbq)},f/r:{hfwd}/{hrev})"] = len(lst)
        line = " ".join(f"{b}x{n}" for b, n in sorted(c.items(), key=lambda kv: -kv[1]))
        refb = REFWIN[d]
        flag = ""
        nonref = {b: lst for b, lst in per_pos[d].items() if b != refb}
        for b, lst in nonref.items():
            hi = [t for t in lst if (t[0] or 0) > 25]
            if hi:
                flag += f" <-- NONREF {b} x{len(lst)} at BQ>=25: BQ={[t[0] for t in hi]} fwd/rev={[('F' if not t[1] else 'R') for t in hi]} starts={[t[3] for t in hi]}"
        print(f"{d:+d} {refb} | {line}{flag}")
    # ref-read BQ floor per position
    floors = {d: (min(v) if v else None) for d, v in qstats.items()}
    print("ref-read min BQ per position:",
          " ".join(f"{d:+d}:{v if v is not None else '-'}" for d, v in sorted(floors.items()) if v is not None and v < 25))

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    scan(bt, "TUMOR")
    scan(bn, "NORMAL")
    bt.close(); bn.close()

if __name__ == "__main__":
    main()