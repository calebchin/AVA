"""Quantify: among tumor/normal reads covering chr16:1268483, what is the A-call rate
stratified by distance from read end. Also list full qname + end dist of every alt read,
and compare with ref reads at similar end positions.
"""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr16", 1268482


def base_at(r):
    seq = r.query_sequence
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == POS:
            return seq[qp].upper(), int(r.query_qualities[qp])
    return None, None


def run(sample, af):
    reads = [r for r in af.fetch(CHROM, POS, POS + 1)
             if not r.is_secondary and not r.is_supplementary and not r.is_unmapped]
    buckets = Counter()
    detail = []
    for r in reads:
        b, q = base_at(r)
        if b is None:
            buckets["del/skip"] += 1
            continue
        enddist = min(POS - r.reference_start, (r.reference_end or 0) - 1 - POS)
        cat = "<=2" if enddist <= 2 else ("3-5" if enddist <= 5 else ("6-10" if enddist <= 10 else ">10"))
        buckets[(cat, b)] += 1
        if b == "A":
            detail.append((r.query_name, ('R' if r.is_reverse else 'F'), ('R1' if r.is_read1 else 'R2'),
                           r.reference_start + 1, r.reference_end, enddist, q, r.mapping_quality,
                           r.get_tag('NM') if r.has_tag('NM') else '-', r.cigarstring))
    print("=" * 60, sample)
    for k in sorted(buckets):
        print(f"  enddist {k[0]:>4} base {k[1]}: {buckets[k]}")
    # alt rate inside vs outside 10bp of end
    inner = sum(v for k, v in buckets.items() if k[0] in ("<=2", "3-5", "6-10") and k[1] == "A")
    inner_n = sum(v for k, v in buckets.items() if k[0] in ("<=2", "3-5", "6-10") and k[1] in "ACGTN")
    outer_a = sum(v for k, v in buckets.items() if k[0] == ">10" and k[1] == "A")
    outer_n = sum(v for k, v in buckets.items() if k[0] == ">10" and k[1] in "ACGTN")
    print(f"  A-calls within 10bp of read end: {inner}/{inner_n} ; beyond 10bp: {outer_a}/{outer_n}")
    for d in detail:
        print("  ALT:", d)
    # also: where do reads that end near the site end? (context of common read-end)
    ends = Counter(r.reference_end for r in reads)
    print("  read-end positions near site:", {e: c for e, c in sorted(ends.items()) if abs(e - 1 - POS) <= 15})


run("tumor", open_tumor())
run("normal", open_normal())