import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 22253328, "C", "A"
pos0 = POS - 1

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print(f"== {name} ==")
    mismatch_at = {}   # reference pos -> list of (read_base, bq)
    for r in fh.fetch(CHROM, pos0 - 120, pos0 + 120):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        if not (r.query_sequence and r.query_qualities is not None):
            continue
        pairs = dict((rp, qp) for qp, rp in r.get_aligned_pairs() if rp is not None and qp is not None)
        if pos0 not in pairs:
            continue
        base = r.query_sequence[pairs[pos0]]
        if base == ALT:
            print(f"  ALT read start={r.reference_start}")
            for rp, qp in sorted(pairs.items()):
                b = r.query_sequence[qp]
                if b != REF and b != ALT:
                    bq = r.query_qualities[qp]
                    tag = " <-- ALT itself" if rp == pos0 else ""
                    bqmark = " LOWBQ" if bq < 25 else ""
                    print(f"    {rp} (offset {rp - pos0:+d}): {b} bq={bq}{bqmark}{tag}")
                    if rp != pos0:
                        mismatch_at.setdefault(rp, []).append(b)
    print(f"  shared extra-mismatch positions: {sorted(mismatch_at.items(), key=lambda kv: -len(kv[1]))[:5]}")