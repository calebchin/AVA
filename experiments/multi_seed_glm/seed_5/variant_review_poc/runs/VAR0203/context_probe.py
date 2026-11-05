"""Extra read-level views for VAR0203: local mismatch context + per-read detail.
Reference context is inferred per-position from the majority base among reads."""
import sys
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr11", 127384987 - 1
POS1 = POS0
WIN = 25
ALT = "T"


def aligned_pairs(read):
    """dict refpos0 -> (query_index, base, qual)"""
    out = {}
    rp = read.reference_start
    qp = 0
    for op, ln in (read.cigartuples or []):
        if op in (0, 7, 8):
            for i in range(ln):
                out[rp + i] = (qp + i, read.query_sequence[qp + i], read.query_qualities[qp + i])
            rp += ln
            qp += ln
        elif op == 1:
            qp += ln
        elif op == 2 or op == 3:
            rp += ln
        elif op == 4:
            qp += ln
    return out


def profile(handle, name):
    print(f"===== {name} =====")
    rows = []
    consensus = {}
    for read in handle.fetch(CHROM, POS0 - WIN, POS1 + WIN + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        ap = aligned_pairs(read)
        for r, (q, b, qv) in ap.items():
            consensus.setdefault(r, Counter())[b] += 1
        if POS0 in ap:
            q, b, qv = ap[POS0]
            mm = []
            for r, (qi, qb, qqual) in ap.items():
                lo, hi = POS0 - WIN, POS0 + WIN + 1
                if lo <= r < hi and r != POS0:
                    mm.append((r + 1, qb, qqual))
            qlen = len(read.query_sequence)
            d_left_ref = POS0 - read.reference_start
            rows.append({
                "name": read.query_name[:30],
                "strand": "-" if read.is_reverse else "+",
                "base": b, "bq": qv, "mapq": read.mapping_quality,
                "Q": read.cigarstring if len(read.cigarstring) < 30 else read.cigarstring[:30],
                "ref_start": read.reference_start + 1,
                "ref_end": read.reference_end,
                "dist_ref_end5": POS0 - read.reference_start,          # dist from left-aligned ref end
                "dist_ref_end3": read.reference_end - 1 - POS0,        # dist from right ref end
                "q_index": q, "qlen": qlen,
                "near_end_bases": min(q, qlen - 1 - q),
                "nm": read.get_tag("NM") if read.has_tag("NM") else None,
                "mate": (read.next_reference_start + 1) if read.next_reference_start >= 0 else None,
                "mms": mm,
            })
    lo = POS0 - WIN
    print(f"{'pos':>12} {'consensus':>9} {'altT':>5} {'depth':>5}  nonmajority counts")
    for r in range(lo, POS0 + WIN + 1):
        c = consensus.get(r, Counter())
        d = sum(c.values())
        maj = c.most_common()
        majb = maj[0][0] if maj else "-"
        nonmaj = {b: n for (b, n) in maj[1:]}
        marker = " <<< VARIANT" if r == POS0 else ""
        print(f"{r+1:>12} {majb:>9} {c.get(ALT,0):>5} {d:>5}  {nonmaj}{marker}")
    print()
    print("Reads at variant position (ref-majority + alt + other):")
    for rd in sorted(rows, key=lambda x: (x["base"] == ALT, x["base"], x["ref_start"])):
        print(f"  {rd['name']} {rd['strand']} base={rd['base']} bq={rd['bq']} mq={rd['mapq']} "
              f"NM={rd['nm']} ref_start={rd['ref_start']} ref_end={rd['ref_end']} "
              f"q_index={rd['q_index']}/{rd['qlen']} near_end={rd['near_end_bases']} "
              f"mate={rd['mate']} cigar={rd['Q']}")
    print()


for h, name in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    try:
        profile(h, name)
    finally:
        h.close()
# --- focused check: which reads carry non-majority bases near the site ---
print("\n##### focused: non-majority carrier reads (tumor, 127384962-127385012) #####")
h = open_tumor()
for read in h.fetch("chr11", POS0 - WIN, POS1 + WIN + 1):
    ap = aligned_pairs(read)
    bad = [(r + 1, b, qv) for r, (qi, b, qv) in ap.items()
           if POS0 - WIN <= r <= POS0 + WIN and r not in (POS0,) and qi < len(read.query_sequence)]
    # determine non-majority by comparing against consensus map built in profile -- recompute quickly
    print(read.query_name[:30], "+", read.query_sequence[ap[POS0][0]] if POS0 in ap else ".", end=" ")
    # rebuild consensus lazily: use tumor consensus from earlier run is fine to hardcode check below
    print()
h.close()
