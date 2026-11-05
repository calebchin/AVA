"""Strand-correct careful recount for VAR0286 locus context."""
import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

POS0 = 85701890  # 0-based
CHROM = "chr12"
COMP = str.maketrans("ACGTN", "TGCAN")

def profile(handle, label):
    base_at = collections.Counter()      # read base (forward orientation, complemented for '-'), at locus
    mm_near = collections.Counter()      # (off, fwdrefbase->readbase) for |off|<=10
    per_read_mm = []
    lens_mm = []
    for r in handle.fetch(CHROM, POS0 - 1, POS0 + 2):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        if seq is None:
            continue
        rev = r.is_reverse
        mm = 0
        for qp, rp, rb in r.get_aligned_pairs(matches_only=True, with_seq=True):
            if rp is None or qp is None or qp < 0 or qp >= len(seq):
                continue
            fwd_ref = rb.upper().translate(COMP) if rev else rb.upper()
            read_base_fwd = seq[qp].upper().translate(COMP) if rev else seq[qp].upper()
            if read_base_fwd != fwd_ref:
                mm += 1
                if abs(rp - POS0) <= 10:
                    mm_near[(rp - POS0, fwd_ref + ">" + read_base_fwd)] += 1
            if rp == POS0:
                base_at[read_base_fwd] += 1
        per_read_mm.append(mm)
        lens_mm.append((r.infer_query_length(), mm))
    print(f"== {label} ==")
    print(" bases at locus (forward orientation):", dict(base_at))
    print(" mismatches within +/-10 of locus (off, ref>read):", sorted(mm_near.items()))
    n_mm = sum(1 for m in per_read_mm if m > 0)
    print(f" reads at locus: {len(per_read_mm)}; with >=1 mismatch anywhere: {n_mm}; total mismatches: {sum(per_read_mm)}")
    return lens_mm

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
lt = profile(bt, "TUMOR")
ln = profile(bn, "NORMAL")
print("TUMOR (len, mm) for reads at locus:", sorted(lt, key=lambda x: (x[1], x[0] or 0), reverse=True)[:12])