"""Final derived statistics for VAR0290: NM/BQ baselines for ref reads, and
Fisher-style comparison of alt vs ref end-distance enrichment.
"""
import sys
import statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr2", 240185712, "A", "G"
POS0 = POS1 - 1


def profile(bam):
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos == POS0:
            rows = list(col.pileups)
            break
    ref_r, alt_r = [], []
    for pr in rows:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        qpos = pr.query_position
        end_dist = min(qpos, aln.query_length - 1 - qpos)
        (alt_r if base == ALT else ref_r if base == REF else []).append(
            {"nm": nm, "bq": bq, "ed": end_dist})
    return ref_r, alt_r


def fisher_1sided(a, b, c, d):
    """Exact one-sided Fisher, 2x2 [[a,b],[c,d]] (hypergeometric P(X>=a))."""
    from math import comb
    n, k = a + b + c + d, a + c
    r = a + b
    lo, hi = max(0, k - (n - r)), min(r, k)
    p_obs = comb(r, a) * comb(n - r, k - a) / comb(n, k)
    p = 0.0
    for x in range(lo, hi + 1):
        px = comb(r, x) * comb(n - r, k - x) / comb(n, k)
        if px <= p_obs * (1 + 1e-9):
            p += px
    return round(p, 5)


for label, bam in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    try:
        ref_r, alt_r = profile(bam)
    except Exception as e:
        print(f"{label}: FAILED {e}")
        continue
    print(f"== {label} ==")
    print("  ref nm dist:", Counter([r["nm"] for r in ref_r]))
    print("  alt nm dist:", Counter([r["nm"] for r in alt_r]))
    ref_nms = [r["nm"] for r in ref_r if r["nm"] is not None]
    alt_nms = [r["nm"] for r in alt_r if r["nm"] is not None]
    if ref_nms and alt_nms:
        print(f"  ref nm median {st.median(ref_nms)}, alt nm median {st.median(alt_nms)}")
    ref_ed = [r["ed"] for r in ref_r]
    alt_ed = [r["ed"] for r in alt_r]
    if ref_ed and alt_ed:
        n_le10_r = sum(1 for x in ref_ed if x <= 10)
        n_le10_a = sum(1 for x in alt_ed if x <= 10)
        p10 = fisher_1sided(n_le10_a, len(alt_ed) - n_le10_a, n_le10_r, len(ref_ed) - n_le10_r)
        n_le20_r = sum(1 for x in ref_ed if x <= 20)
        n_le20_a = sum(1 for x in alt_ed if x <= 20)
        p20 = fisher_1sided(n_le20_a, len(alt_ed) - n_le20_a, n_le20_r, len(ref_ed) - n_le20_r)
        print(f"  enddist<=10: alt {n_le10_a}/{len(alt_ed)} vs ref {n_le10_r}/{len(ref_ed)}  Fisher p={p10}")
        print(f"  enddist<=20: alt {n_le20_a}/{len(alt_ed)} vs ref {n_le20_r}/{len(ref_ed)}  Fisher p={p20}")
        n_le30_r = sum(1 for x in ref_ed if x <= 30)
        print(f"  ref frac_enddist<=30: {n_le30_r}/{len(ref_ed)}")
    ref_bq = [r["bq"] for r in ref_r]
    print(f"  ref bq mean {round(st.mean(ref_bq),1)} median {st.median(ref_bq)}")