import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr4", 100597582  # 1-based; 0-based 100597581
pos0 = POS - 1

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    ctx = {}
    for r in fh.fetch(CHROM, pos0, pos0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        if seq is None or r.reference_start is None:
            continue
        # build CIGAR-aligned base at pos
        rp = r.reference_start
        qp = 0
        base = None
        for op, l in r.cigartuples or []:
            if op in (0, 7, 8):
                if rp <= pos0 < rp + l:
                    base = seq[qp + (pos0 - rp)]
                    break
                rp += l; qp += l
            elif op in (2, 3):
                rp += l
            elif op in (1, 4):
                qp += l
            elif op != 5:
                pass
        if base is None:
            continue
        # context: +-10 bases from read sequence where aligned
        lo = max(pos0 - 10, r.reference_start)
        hi = min(pos0 + 11, rp_end := r.reference_end or 0)
        # walk again for context
        rp = r.reference_start; qp = 0
        out = []
        for op, l in r.cigartuples or []:
            if op in (0, 7, 8):
                for i in range(l):
                    g = rp + i
                    if lo <= g < hi:
                        out.append(seq[qp + i])
                rp += l; qp += l
            elif op in (2, 3):
                rp += l
            elif op in (1, 4):
                qp += l
        ctx.setdefault(base, []).append("".join(out))
    print(f"== {name} ==")
    for b, css in ctx.items():
        from collections import Counter
        c = Counter(css)
        print(f"  base {b}: n={len(css)} distinct contexts={len(c)}")
        for s, n in c.most_common(5):
            print(f"    {s} x{n}")
