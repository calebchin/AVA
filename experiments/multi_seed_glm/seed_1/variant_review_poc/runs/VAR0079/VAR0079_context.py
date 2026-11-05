#!/usr/bin/env python3
"""VAR0079 follow-up: local consensus sequence + per-position base fractions near locus."""
import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr8", 52328800
LO, HI = POS1 - 40, POS1 + 40

def walk_base(r, p0):
    """query base aligned to 0-based ref pos p0, or None."""
    seq = r.query_sequence
    roff = r.reference_start
    qoff = 0
    for op, ln in (r.cigartuples or []):
        if op in (0, 7, 8):
            if roff <= p0 < roff + ln:
                return seq[qoff + (p0 - roff)] if qoff + (p0 - roff) < len(seq) else None
            qoff += ln; roff += ln
        elif op == 1: qoff += ln
        elif op in (2, 3): roff += ln
        elif op == 4: qoff += ln
    return None

def bq_at(r, p0):
    seq = r.query_sequence
    roff = r.reference_start; qoff = 0
    qs = r.query_qualities
    for op, ln in (r.cigartuples or []):
        if op in (0, 7, 8):
            if roff <= p0 < roff + ln:
                i = qoff + (p0 - roff)
                return qs[i] if i < len(qs) else None
            qoff += ln; roff += ln
        elif op == 1: qoff += ln
        elif op in (2, 3): roff += ln
        elif op == 4: qoff += ln
    return None

def main():
    for name in ("tumor", "normal"):
        bam = bam_access.open_tumor() if name == "tumor" else bam_access.open_normal()
        reads = [r for r in bam.fetch(CHROM, LO, HI)
                 if not r.is_secondary and not r.is_supplementary and not r.is_duplicate]
        print(f"===== {name} (n={len(reads)} primary non-dup) =====")
        cons = []
        for p0 in range(LO, HI):
            bases = [walk_base(r, p0) for r in reads]
            bases = [b.upper() for b in bases if b]
            if not bases:
                cons.append("-")
                continue
            best = max(set(bases), key=bases.count)
            frac = bases.count(best) / len(bases)
            cons.append(best.upper() if frac >= 0.5 else best.lower())
        seq = "".join(cons)
        print("consensus 5bp window around locus:")
        print("  52328780+ :", seq[20:60], " <-- locus at index 39 ('^')")
        loc = seq.index("", 0) if False else None
        print("  ", seq[:40], "|", seq[40:])
        print("per-position counts 52328790..52328810:")
        for p0 in range(POS1 - 11, POS1 + 5):
            bases = [walk_base(r, p0) for r in reads]
            bases = [b.upper() for b in bases if b]
            from collections import Counter
            c = Counter(bases)
            n = sum(c.values())
            t = c.get("T", 0)
            bqs = [bq_at(r, p0) for r in reads if walk_base(r, p0) and walk_base(r, p0).upper() == "T"]
            print(f"  {p0+1}: n={n} {dict(c)} T_frac={t/max(n,1):.3f} " +
                  (f"T_BQs={bqs}" if bqs else ""))

if __name__ == "__main__":
    main()