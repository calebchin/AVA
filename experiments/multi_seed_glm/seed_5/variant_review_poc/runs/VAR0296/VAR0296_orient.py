#!/usr/bin/env python
"""Original-orientation 3'-end distance baseline + singleton confident-error check."""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr1", 89392027 - 1
REF, ALT = "T", "A"

for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    ref_d3 = []
    alt_d3 = []
    ref_fwd_frac3 = 0
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment; q = pr.query_position
            if q is None or a.query_sequence is None: continue
            rlen = len(a.query_sequence)
            b = a.query_sequence[q].upper()
            bq = int(a.query_qualities[q]) if a.query_qualities else None
            # distance (in original read coordinates) from the original 3' end:
            # fwd reads: orig pos == qpos -> dist to 3' = rlen-1-qpos
            # rev reads: orig pos = rlen-1-qpos -> dist to 3' = qpos
            d3 = (rlen - 1 - q) if not a.is_reverse else q
            d5 = q if not a.is_reverse else (rlen - 1 - q)
            if b == ALT:
                alt_d3.append((d3, d5, rlen, bq, a.query_name))
            elif b == REF:
                ref_d3.append(d3)
    ref_d3s = sorted(ref_d3)
    n = len(ref_d3s)
    def frac(arr, t):
        return sum(1 for x in arr if x <= t) / len(arr)
    print(f"== {label}: ref n={n}")
    for t in (5, 10, 12, 20, 30):
        print(f"   ref dist-to-original-3' <= {t}: {frac(ref_d3s, t):.3f}")
    print(f"   ref median d3={ref_d3s[n//2]}")
    print(f"   alt (d_org3, d_org5, rlen, bq): {sorted([(d3, d5, l, q, nm.split(':')[-1]) for d3, d5, l, q, nm in alt_d3])}")
    from scipy.stats import binomtest
    p10 = frac(ref_d3s, 10); p12 = frac(ref_d3s, 12); p30 = frac(ref_d3s, 30)
    print(f"   binom alt d3<=10 ({sum(d3<=10 for d3,_,_,_,_ in alt_d3)}/8 vs p={p10:.3f}): {binomtest(sum(d3<=10 for d3,_,_,_,_ in alt_d3), 8, p10, 'greater').pvalue:.5f}")
    print(f"   binom alt d3<=12: {binomtest(sum(d3<=12 for d3,_,_,_,_ in alt_d3), 8, p12, 'greater').pvalue:.5f}")
    bam.close()

# +-100 window: confident single-base mismatches (BQ>=27) at NON-site columns: are they end-of-read?
print("\n== Confident (BQ>=27) mismatches at non-site columns, +-100 window")
def proxy_cols(bam):
    cols = {}
    for col in bam.pileup(CHROM, POS0 - 100, POS0 + 100 + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        cnt = Counter()
        for pr in col.pileups:
            a = pr.alignment; q = pr.query_position
            if q is None or a.query_sequence is None: continue
            cnt[a.query_sequence[q].upper()] += 1
        if cnt: cols[col.reference_pos] = cnt.most_common(1)[0][0]
    return cols

for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    cols = proxy_cols(bam)
    colcounts = Counter()   # how many confident mismatches per column
    rows = []
    for col in bam.pileup(CHROM, POS0 - 100, POS0 + 100 + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        refb = cols.get(p)
        for pr in col.pileups:
            a = pr.alignment; q = pr.query_position
            if q is None or a.query_sequence is None: continue
            b = a.query_sequence[q].upper()
            bq = int(a.query_qualities[q]) if a.query_qualities else 0
            if b != refb and bq >= 27:
                rlen = len(a.query_sequence)
                d3 = (rlen - 1 - q) if not a.is_reverse else q
                rows.append((p - POS0, refb, b, bq, a.is_reverse, q, rlen, d3))
                colcounts[p] += 1
    print(f"  {label}: confident mismatches={len(rows)}")
    for r in sorted(rows):
        print(f"    off={r[0]:+4d} {r[1]}>{r[2]} q{r[3]} rev={r[4]} qpos={r[5]}/{r[6]} d_org3={r[7]}")
    mult = {p: c for p, c in colcounts.items() if c >= 2}
    print(f"    columns with >=2 confident mismatches: {len(mult)} {dict(sorted((p-POS0, c) for p, c in mult.items()))}")
    bam.close()