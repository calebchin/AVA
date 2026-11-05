#!/usr/bin/env python
"""VAR0176 context check: per-position read-base composition +-10bp in tumor/normal,
using each read's reference base from aligned_pairs (with_seq)."""
import sys, collections, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr4", 3410974, "C", "T"
POS0 = POS1 - 1
WIN = 10


def scan(bam, tag):
    lo, hi = POS0 - WIN, POS0 + WIN + 1
    counts = {rp: {b: 0 for b in "ACGTN"} for rp in range(lo, hi)}
    refbase = {}
    nbases = {rp: 0 for rp in range(lo, hi)}
    fetch = bam.fetch(CHROM, lo, hi)
    nreads = 0
    for a in fetch:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        nreads += 1
        ap = a.get_aligned_pairs(with_seq=True)
        if ap is None:
            continue
        for qp, rp, sb in ap:
            if rp is None or qp is None or sb is None:
                continue
            if lo <= rp < hi:
                rp1 = rp
                b = a.query_sequence[qp].upper()
                counts[rp1][b] = counts[rp1].get(b, 0) + 1
                nbases[rp1] += 1
                refbase[rp1] = sb.upper()
    out = []
    for rp in range(max(lo, POS0 - 6), min(hi, POS0 + 7)):
        c = counts[rp]
        nonref = {b: v for b, v in c.items() if v and b != refbase[rp]}
        top = sorted(c.items(), key=lambda kv: -kv[1])[:2]
        out.append(f"{rp + 1} ref={refbase.get(rp)} {' '.join(f'{b}:{v}' for b, v in top)} nonref={nonref}")
    print(f"[{tag}] reads_spanning={nreads}")
    for line in out:
        print(f"  {line}")
    # count of reads carrying ALT at the doublet position rp0=3410972 (0-based)
    for rpname in (POS0 - 1, POS0, POS0 + 1):
        cc = collections.Counter()
        for a in bam.fetch(CHROM, rpname, rpname + 1):
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            for qp, rp, sb in (a.get_aligned_pairs(with_seq=True) or []):
                if rp == rpname and qp is not None:
                    cc[a.query_sequence[qp].upper()] += 1
                    break
        print(f"  pos0={rpname} (1-based {rpname + 1}) composition: {dict(cc)}")


bt = bam_access.open_tumor()
scan(bt, "TUMOR"); bt.close()
bn = bam_access.open_normal()
scan(bn, "NORMAL"); bn.close()