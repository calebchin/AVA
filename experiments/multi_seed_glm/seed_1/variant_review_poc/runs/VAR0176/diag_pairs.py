"""Resolve pysam aligned_pairs ref-position semantics at the VAR0176 locus."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

bt = bam_access.open_tumor()
found = 0
for r in bt.fetch("chr4", 3410974 - 500, 3410974 + 500):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    pairs = [(qp, rp) for qp, rp in r.get_aligned_pairs()
             if 3410974 - 3 <= (rp or -99) <= 3410974 + 3]
    if not pairs:
        continue
    print("read", r.query_name, "ref_start", r.reference_start, "mapq", r.mapping_quality)
    for qp, rp in pairs:
        b = r.query_sequence[qp] if qp is not None else None
        q = int(r.query_qualities[qp]) if qp is not None else None
        print(f"   rp={rp} (0-based locus={3410974 - 1}) qp={qp} base={b} BQ={q}")
    found += 1
    if found >= 6:
        break