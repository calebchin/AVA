# Per-position base counts, separating the 7 alt-supporting read names from the rest (tumor)
import sys
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr3", 75808336
LO, HI = POS0 - 70, POS0 + 40

bam = bam_access.open_tumor()
# identify alt reads by (name, next_reference_start) at locus
alt_keys = set()
win = defaultdict(lambda: defaultdict(int))  # rp -> base -> count (ALL reads)
for a in bam.fetch(CHROM, LO, HI + 1):
    if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
        continue
    if a.query_sequence is None:
        continue
    qseq = a.query_sequence.upper()
    qual = a.query_qualities
    key = (a.query_name, a.is_reverse)
    for qp, rp in a.get_aligned_pairs(matches_only=True):
        if rp is None or qp is None or rp < LO or rp > HI:
            continue
        bq = qual[qp] if qual is not None else None
        if bq is None or bq >= 30:
            win[rp][qseq[qp]] += 1
        if rp == POS0 and qseq[qp] == "A":
            alt_keys.add((a.query_name, a.is_reverse, a.reference_start))

print("alt read keys:", sorted(alt_keys))
print("\npositions where >=2 reads BQ>=30 differ from local majority, grouped:")
bam.close()

# per-position: does the alt (reverse, start>=75808272) group differ from the rest?
bam = bam_access.open_tumor()
alt_bases = defaultdict(Counter)
ref_bases = defaultdict(Counter)
for a in bam.fetch(CHROM, LO, HI + 1):
    if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
        continue
    if a.query_sequence is None:
        continue
    qseq = a.query_sequence.upper()
    qual = a.query_qualities
    key = (a.query_name, a.is_reverse, a.reference_start)
    is_alt = key in alt_keys
    for qp, rp in a.get_aligned_pairs(matches_only=True):
        if rp is None or qp is None or rp < LO or rp > HI:
            continue
        bq = qual[qp] if qual is not None else None
        if bq is None or bq < 30:
            continue
        grp = alt_bases if is_alt else ref_bases
        grp[rp][qseq[qp]] += 1

for rp in sorted(alt_bases):
    if not alt_bases[rp]:
        continue
    ref_dom = ref_bases[rp].most_common(3)
    alt_dom = alt_bases[rp].most_common(3)
    if ref_dom and alt_dom and ref_dom[0][0] != alt_dom[0][0]:
        print(f"pos 1-based {rp+1}: alt-reads {dict(alt_bases[rp])}  ref-reads {dict(ref_bases[rp])}")
print("(no output above = no position where alt and ref read groups have different dominant bases, other than locus)")
bam.close()