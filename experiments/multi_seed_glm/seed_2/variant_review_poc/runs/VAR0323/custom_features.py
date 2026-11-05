#!/usr/bin/env python
"""Custom extra views for VAR0323 (chr11:64774081 A>T). Fetches each BAM ONCE.

Fixes vs my first attempt: true per-column consensus mismatches (no reference FASTA
needed) to detect local misalignment / co-mismatch clusters around the locus.
"""
import sys, json
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS0, REF, ALT = "chr11", 64774081 - 1, "A", "T"
WIN = 30
LO, HI = POS0 - WIN, POS0 + WIN

def collect(bam):
    """One pass: read info for the locus + aligned (refpos -> base) map for window."""
    locus, spans = [], []
    for a in bam.fetch(CHROM, LO, HI + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        qs = a.query_sequence
        if qs is None or a.cigartuples is None:
            continue
        cols = {}
        rp, qp = a.reference_start, 0
        for op, l in a.cigartuples:
            if op in (0, 7, 8):
                for i in range(l):
                    p = rp + i
                    if qs[qp + i].upper() != "N":
                        if LO <= p <= HI:
                            cols[p] = (qs[qp + i].upper(),
                                       a.query_qualities[qp + i] if a.query_qualities else None)
                if rp <= POS0 < rp + l:
                    locus.append((a, qp + (POS0 - rp)))
                rp += l; qp += l
            elif op in (1, 4):
                qp += l
            elif op in (2, 3):
                rp += l
        if cols:
            spans.append((a, cols))
    return locus, spans

def consensus(spans, min_bq=0):
    per = defaultdict(Counter)
    for a, cols in spans:
        for p, (b, q) in cols.items():
            if (q or 0) >= min_bq:
                per[p][b] += 1
    cons = {}
    for p, c in per.items():
        tot = sum(c.values())
        cons[p] = (c.most_common(1)[0][0], tot, c)
    return cons

def profile(name):
    bam = bam_access.open_tumor() if name == "TUMOR" else bam_access.open_normal()
    locus, spans = collect(bam)
    bam.close()
    cons = consensus(spans)
    cons_hp = consensus(spans, min_bq=20)
    # ref sequence context from high-quality consensus
    ctx = "".join(cons_hp.get(p, ("?",))[0] for p in range(LO, HI + 1))
    mid = LO + (HI - LO) // 2
    print(f"[{name}] locus-aligned reads={len(locus)} consensus(HQ) context +/-30bp:")
    print(f"   {ctx[:WIN]}[{ctx[WIN]}]{ctx[WIN+1:]}")
    # per-column disagreement counts (HQ consensus, exclude locus col)
    dis = defaultdict(int)
    for p in range(LO, HI + 1):
        if p == POS0 or p not in cons_hp:
            continue
        cb, tot, _ = cons_hp[p]
        n_dis = sum(1 for a, cols in spans if p in cols and cols[p][0] != cb)
        if n_dis:
            dis[p - POS0] = (n_dis, tot, cb, cons[p][2])
    print(f"[{name}] columns with >=1 disagreement (offset from locus: count,depth,consensus,cnt):")
    for k in sorted(dis):
        if dis[k][0] >= 2 and abs(k) > 1:
            print(f"   offset {k:+d}: {dis[k]}")
    hi_cols = {k: v for k, v in dis.items() if v[0] >= max(2, v[1] * 0.05)}
    print(f"[{name}] high-disagreement columns: {hi_cols if hi_cols else 'none'}")
    # alt-read mismatch profile vs consensus
    alt_rows = []
    for a, qp in locus:
        b = a.query_sequence[qp].upper()
        bq = a.query_qualities[qp] if a.query_qualities else None
        if b == ALT:
            mm = [p for p in range(LO, HI + 1) if p != POS0 and p in cons_hp
                  and a.query_sequence is not None]
            # recompute aligned map for this read
            cols = {}
            rp2, qp2 = a.reference_start, 0
            for op, l in (a.cigartuples or []):
                if op in (0, 7, 8):
                    for i in range(l):
                        if rp2 + i in cons_hp:
                            cols[rp2 + i] = a.query_sequence[qp2 + i].upper()
                    rp2 += l; qp2 += l
                elif op in (1, 4):
                    qp2 += l
                elif op in (2, 3):
                    rp2 += l
            diffs = [(p - POS0, cols[p], cons_hp[p][0]) for p in sorted(cols)
                     if cols[p] != cons_hp[p][0] and p != POS0]
            alt_rows.append(dict(qname=a.query_name, start=a.reference_start,
                                 mate=a.next_reference_start, tlen=a.template_length,
                                 rev=a.is_reverse, readlen=a.query_length,
                                 flag_mm=[int(a.get_tag("NM")) if a.has_tag("NM") else -1][0],
                                 n_diff_vs_consensus_in_60bp=len(diffs),
                                 diffs=diffs[:12]))
    print(f"[{name}] alt reads vs consensus:")
    for r in alt_rows:
        print("   ", json.dumps(r))
    # other-base read detail
    oth = [dict(qname=a.query_name, base=a.query_sequence[qp].upper(),
                bq=a.query_qualities[qp] if a.query_qualities else None,
                nm=int(a.get_tag("NM")) if a.has_tag("NM") else -1,
                start=a.reference_start) for a, qp in locus
           if a.query_sequence[qp].upper() not in (REF, ALT)]
    print(f"[{name}] other-base reads: {oth}")
    return alt_rows

profile("TUMOR")
profile("NORMAL")