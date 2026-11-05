"""Calibration: end_dist distribution for REF vs ALT reads at the site (tumor+normal),
plus per-read table of ref read end_dists."""
import os, sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS0 = 226012; CHROM = "chr7"; REF, ALT = "T", "C"


def qpos_at(a, pos0):
    rp = a.reference_start; qp = 0; qpos = None
    for op, l in a.cigartuples:
        if op in (0, 7, 8):
            if rp <= pos0 < rp + l:
                qpos = qp + (pos0 - rp); break
            rp += l; qp += l
        elif op == 2:
            if rp <= pos0 < rp + l:
                break
            rp += l
        elif op == 4:
            qp += l
        elif op == 1:
            qp += l
    return qpos


def ed(bam):
    eds = {REF: [], ALT: []}
    for a in bam.fetch(CHROM, POS0, POS0 + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        qp = qpos_at(a, POS0)
        if qp is None:
            continue
        b = a.query_sequence[qp].upper()
        if b in eds:
            ql = len(a.query_sequence)
            eds[b].append(min(qp, ql - 1 - qp))
    c = {k: Counter(v) for k, v in eds.items()}
    for k in eds:
        v = eds[k]
        if v:
            print(f"{k}: n={len(v)} end_dist median={st.median(v)} mean={round(st.mean(v),1)} "
                  f"frac<=5={round(sum(1 for x in v if x<=5)/len(v),3)} frac<=10={round(sum(1 for x in v if x<=10)/len(v),3)}")
        print("   dist hist:", dict(sorted(c[k].items())))
    return eds


print("TUMOR:")
bt = bam_access.open_tumor(); ed(bt); bt.close()
print("NORMAL:")
bn = bam_access.open_normal(); ed(bn); bn.close()