#!/usr/bin/env python
"""Final probes for VAR0114:
(1) BQ context of the two alt-supporting reads across the +-15bp window (is read
    10300 a low-quality tail read?)
(2) A wider window scan for low-frequency non-ref signals in the TUMOR near the
    locus (look for satellite copies of the T-supporting haplotype)."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

QN = {"K00139:315:HKKFGBBXX:7:2203:21604:43421",
      "K00139:315:HKKFGBBXX:7:2220:22538:10300"}
ALT_FRAG_RANGES = [(80705331, 80705463), (80705407, 80705463), (80705402, 80705464)]

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

# 1. alt-read base-quality/context walk  -- reads were already characterized; instead:
#    BQ at 05449 and 05454 for read 10300 & 43421, plus the ref-BQ distribution at locus.
print("=== ALT-SUPPORT READS: BQ at key neighbor positions (genomic fwd) ===")
def bq_at(bam, p, qn):
    p0 = p - 1
    out = []
    for col in bam.pileup("chr13", p0, p0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.query_name in qn and pr.query_position is not None:
                bq = int(a.query_qualities[pr.query_position]) if a.query_qualities else None
                out.append((a.query_name[-10:], "-" if a.is_reverse else "+",
                            a.query_sequence[pr.query_position].upper(), bq))
    return out
for p in (80705441, 80705449, 80705452, 80705454):
    print(" TUMOR", p, bq_at(bt, p, QN))

# 2. ref-read BQ at locus distribution
print("=== TUMOR REF-read BQ at locus ===")
p0 = 80705451
bqs = []
for col in bt.pileup("chr13", p0, p0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != p0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if pr.query_position is not None and a.query_sequence[pr.query_position].upper() == "C":
            bqs.append(int(a.query_qualities[pr.query_position]))
bqs.sort()
print("  sorted BQs:", bqs)

# 3. wide scan (+/-120bp): positions with a MINORITY non-ref signal (>=1 read)
#    in the tumor, with counts; same for the normal for comparison.
def minority_scan(bam, lo, hi, ref=None):
    hits = []
    for p in range(lo, hi + 1):
        p0 = p - 1
        c = {}
        d = 0
        for col in bam.pileup("chr13", p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p0:
                continue
            for pr in col.pileups:
                if pr.query_position is None:
                    continue
                d += 1
                b = pr.alignment.query_sequence[pr.query_position].upper()
                c[b] = c.get(b, 0) + 1
        if not c:
            continue
        maj, m = max(c.items(), key=lambda kv: kv[1])
        nonref = {b: n for b, n in c.items() if n < d // 2}
        if nonref and d >= 10:
            hits.append((p, d, maj, m, " ".join(f"{b}:{n}" for b, n in sorted(nonref.items()))))
    return hits

print("=== TUMOR minority alleles +80705331..80705572 (locus +/-120bp) ===")
for h in minority_scan(bt, 80705331, 80705572):
    print("  pos", h[0], "depth", h[1], "majority", f"{h[2]}:{h[3]}", "| minority:", h[4])
print("=== NORMAL minority alleles ===")
for h in minority_scan(bn, 80705331, 80705572):
    print("  pos", h[0], "depth", h[1], "majority", f"{h[2]}:{h[3]}", "| minority:", h[4])
bt.close(); bn.close()