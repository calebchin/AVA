import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam, collections

CHROM, POS, REF, ALT = "chr4", 3410974, "C", "T"
idx = POS - 1

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print(f"=== {name} ===")
    ref_nms = []
    alt_nms = []
    alt_mismatch_pos = []
    alt_mate_spread = collections.Counter()
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        # reference sequence-based check of the called base
        b = r.query_sequence[r.query_alignment_start + (POS - 1 - r.reference_start)] if r.cigartuples is not None else None
        # safer: use alignment pairs
        qpos = r.get_reference_positions().index(idx) if idx in r.get_reference_positions() else None
        if qpos is None:
            print("  (read does not span site)", r.query_name)
            continue
        base = r.query_sequence[qpos]
        bq = r.query_qualities[qpos]
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if base == ALT:
            alt_nms.append(nm)
            # positions of mismatches along read alignment
            mism = []
            refseq = pysam.FastaFile().fetch(CHROM, r.reference_start, r.reference_end) if False else None
            try:
                pairs = r.get_aligned_pairs(matches_only=False)
                for p in pairs:
                    if p[0] is not None and p[1] is not None:
                        pass
            except Exception:
                pass
            # count mismatches by comparing to reference via reads
            alt_mate_spread[r.reference_start] += 1
        tag = base if base == ALT else ("ref" if base == REF else base)
        if base == REF:
            ref_nms.append(nm)
        else:
            print(f"  non-ref read: base={base} bq={bq} nm={nm} strand={'+' if not r.is_reverse else '-'} start={r.reference_start} mapq={r.mapping_quality}")
    print(f"  ref reads n={len(ref_nms)} NM median/min/max = {sorted(ref_nms)[len(ref_nms)//2] if ref_nms else None}/{min(ref_nms) if ref_nms else None}/{max(ref_nms) if ref_nms else None}, NM hist={collections.Counter(ref_nms)}")
    print(f"  alt reads n={len(alt_nms)} NM hist={collections.Counter(alt_nms)}")
    fh.close()