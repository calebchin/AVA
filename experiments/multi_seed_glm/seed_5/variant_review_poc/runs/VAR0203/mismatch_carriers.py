"""Which tumor/normal reads carry non-majority bases in the window around VAR0203."""
import sys
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr11", 127384987 - 1
WIN = 25


def aligned_pairs(read):
    out = {}
    rp, qp = read.reference_start, 0
    for op, ln in (read.cigartuples or []):
        if op in (0, 7, 8):
            for i in range(ln):
                out[rp + i] = read.query_sequence[qp + i]
            rp += ln; qp += ln
        elif op == 1:
            qp += ln
        elif op in (2, 3):
            rp += ln
        elif op == 4:
            qp += ln
    return out


for h, name in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    print(f"===== {name} =====")
    consensus = {}
    cache = {}
    for read in h.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        ap = aligned_pairs(read)
        cache[read] = ap
        for r, b in ap.items():
            consensus.setdefault(r, Counter())[b] += 1
    for read, ap in cache.items():
        q2ref = {}
        rp, qp = read.reference_start, 0
        for op, ln in (read.cigartuples or []):
            if op in (0, 7, 8):
                for i in range(ln):
                    q2ref[rp + i] = qp + i
                rp += ln; qp += ln
            elif op == 1:
                qp += ln
            elif op in (2, 3):
                rp += ln
            elif op == 4:
                qp += ln
        bad = []
        for r in sorted(ap):
            maj = consensus[r].most_common(1)[0][0]
            if ap[r] != maj and POS0 - WIN <= r <= POS0 + WIN:
                qi = q2ref[r]
                bad.append((r + 1, ap[r], read.query_qualities[qi],
                            "NEAREND" if qi <= 4 or qi >= len(read.query_sequence) - 5 else ""))
        if bad:
            print(f"  {read.query_name[:34]} strand={'-' if read.is_reverse else '+'} "
                  f"mapq={read.mapping_quality} ref_start={read.reference_start+1} "
                  f"qlen={len(read.query_sequence)} NM={read.get_tag('NM') if read.has_tag('NM') else '?'}")
            for p, b, q, tag in bad:
                mark = "  <-- VAR SITE" if p == POS0 + 1 else ""
                print(f"      {p} {consensus[p-1].most_common(1)[0][0]}>{b} bq={q} "
                      f"qi={q2ref[p-1]}/{len(read.query_sequence)} {tag}{mark}")
    h.close()
    print()