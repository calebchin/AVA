#!/usr/bin/env python
"""Custom v5: quantify per-read quality/junk across the +/-15 window for ALL
tumor reads: count low-BQ (<=15) bases and high-BQ mismatches vs the NM0
reference consensus, for ref reads and alt reads separately, by strand.
Decides whether the alt reads' low-BQ flank junk is extraordinary or a normal
feature of reads covering this span."""
import sys
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr1", 12700623
POS0 = POS1 - 1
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

def main():
    bt = bam_access.open_tumor()
    rows = []
    for aln in bt.fetch(CHROM, POS0 - 16, POS0 + 16):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        r2q = refmap(aln)
        if POS0 not in r2q:
            continue
        base = aln.query_sequence[r2q[POS0]].upper()
        qual = aln.query_qualities; seq = aln.query_sequence
        lowq = hi_mism = 0
        bqvals = []
        for d in range(-15, 16):
            p = POS0 + d
            if p not in r2q:
                continue
            q = r2q[p]; b = seq[q].upper(); bq = int(qual[q]) if qual else None
            bqvals.append(bq)
            if d == 0:
                continue
            if bq is not None and bq <= 15:
                lowq += 1
            elif REFWIN[d] and b != REFWIN[d]:
                hi_mism += 1
        mq = sum(v for v in bqvals if v is not None) / len(bqvals) if bqvals else None
        rows.append(dict(cat="ALT" if base == "T" else "REF",
                         rev=aln.is_reverse, mapq=aln.mapping_quality,
                         lowq=lowq, hi_mism=hi_mism, meanbq=round(mq, 1),
                         ref_start=int(aln.reference_start)))
    bt.close()
    for cat in ("ALT", "REF"):
        sub = [r for r in rows if r["cat"] == cat]
        lowq_list = sorted(r["lowq"] for r in sub)
        hi_list = sorted(r["hi_mism"] for r in sub)
        rev = sum(1 for r in sub if r["rev"])
        print(f"{cat}: n={len(sub)} (rev={rev})  lowq(BQ<=15 in +/-15, excl site): "
              f"n_le2={sum(1 for x in lowq_list if x <= 2)}  distr={lowq_list}")
        print(f"      high-BQ flank mismatches distr={hi_list}")
    print("\nALT reads:")
    for r in rows:
        if r["cat"] == "ALT":
            print(f"   start={r['ref_start']} mapq={r['mapq']} lowq={r['lowq']} "
                  f"hi_mism={r['hi_mism']} meanBQ={r['meanbq']}")
    # distribution of lowq among REF reads to contextualize
    sub = [r["lowq"] for r in rows if r["cat"] == "REF"]
    import statistics as st
    print(f"\nREF lowq: mean={st.mean(sub):.2f} median={st.median(sub)} max={max(sub)}")

if __name__ == "__main__":
    main()