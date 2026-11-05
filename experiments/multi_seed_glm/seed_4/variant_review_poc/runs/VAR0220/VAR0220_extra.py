import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr12", 106452675
W = 12  # local window +/- W bp
REF0 = POS - 1  # 0-based variant position

# 1) Per-position base distribution in a +/-12bp window, excluding flags dup/secondary/supplementary
for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bf = opener()
    per_pos = collections.defaultdict(collections.Counter)
    for r in bf.fetch(CHROM, REF0 - W, REF0 + W + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None or r.reference_start is None:
            continue
        for qidx, ref in r.get_aligned_pairs(matches_only=True):
            if ref is None or qidx is None or qidx >= len(seq) or not (REF0 - W <= ref < REF0 + W + 1):
                continue
            per_pos[ref][seq[qidx].upper()] += 1
    bf.close()
    print(f"== {name} window +/-{W} ==")
    for ref in sorted(per_pos):
        c = per_pos[ref]
        if sum(c.values()) >= 15:
            tag = " <-- VAR" if ref == REF0 else ""
            print(f"  {CHROM}:{ref+1}: {dict(c.most_common())}{tag}")

# 2) For each tumor alt read: full mismatch profile (positions of non-ref query bases) vs REF
bf = open_tumor()
n_alt = 0
starts = set()
mismatch_positions_relative = collections.Counter()
other_mm = 0
for r in bf.fetch(CHROM, REF0 - 200, REF0 + 200):
    if r.is_secondary or r.is_supplementary:
        continue
    seq = r.query_sequence
    if seq is None or r.reference_start is None:
        continue
    has_alt = False
    refstart = r.reference_start
    for qidx, ref in r.get_aligned_pairs(matches_only=True):
        if ref is None or qidx is None or qidx >= len(seq):
            continue
        if ref == REF0 and seq[qidx].upper() == "G":
            has_alt = True
    if not has_alt:
        continue
    n_alt += 1
    starts.add(refstart)
    # mismatches relative to reference: use NM and re-derive by comparing to consensus pileup? no ref genome.
    # Instead: relative offset of any G-vs-C context is meaningless; use NM vs neighbors below.
    # collect the relative offset of the variant base within the read:
    for qidx, ref in r.get_aligned_pairs(matches_only=True):
        if ref == REF0:
            offset_from_start = qidx
            offset_from_end = len(seq) - 1 - qidx
            break
    else:
        continue
    mismatch_positions_relative[(offset_from_start, offset_from_end)] += 1
bf.close()
print(f"tumor alt reads={n_alt}, distinct fragment starts={len(starts)}")
print("alt base (offset_from_start, offset_from_end) per read:", dict(mismatch_positions_relative))