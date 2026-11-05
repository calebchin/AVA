import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

chrom, pos, ref, alt = "chr7", 130174400, "G", "A"  # 1-based
p0 = pos - 1
tag = "VAR0289-custom"
for label, f in (("tumor", open_tumor()), ("normal", open_normal())):
    print(f"== {label} ==")
    n_alt = 0
    for r in f.fetch(chrom, p0, pos):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        qs = r.query_alignment_start
        # find query offset of the locus
        off = None
        for qp, rp in r.get_aligned_pairs(matches_only=False, with_seq=False):
            if rp == p0:
                off = qp
                break
        if off is None:
            continue
        base = seq[off]
        is_alt = base == alt
        info = []
        if is_alt:
            n_alt += 1
            # other mismatches vs ref within aligned portion using reference get_sequence
            try:
                qseq = r.query_alignment_sequence
                rseq = f.get_reference_sequence()
            except Exception:
                rseq = ""
            mism = []
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                if qp is None or rp is None:
                    continue
                rb = rseq[rp] if 0 <= rp < len(rseq) else "N"
                qb = r.query_sequence[qp]
                if qb.upper() != rb.upper():
                    mism.append((rp - p0, rb, qb))
            info.append(f"otherMism={mism}")
            print(f"ALT base at locus, strand={r.is_reverse}, mateStart={min(x[1] for x in r.get_aligned_pairs(matches_only=False) if x[1] is not None)}, info={info}")
    print(f"{label} alt reads seen: {n_alt}")
