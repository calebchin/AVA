import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

chrom, pos = "chr13", 23686766  # 1-based
for name, op in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bam = op()
    print(f"== {name} ==")
    alts = []
    for r in bam.fetch(chrom, pos-1, pos):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        # base at pos
        rp = r.reference_start  # 0-based
        off = (pos-1) - rp
        if off < 0 or off >= len(r.query_alignment_sequence or ''):
            continue
        qpos = r.get_query_offset if False else None
        # use aligned pairs
        base = None
        for qp, refp in r.get_aligned_pairs(matches_only=True):
            if refp == pos-1:
                base = r.query_sequence[qp]
                break
        if base and base == "A":
            alts.append(r)
    for r in alts:
        pairs = r.get_aligned_pairs(matches_only=True)
        dists_ref = [(pos-1) - p[1] for p in pairs if p[1] is not None]
        d = min(abs(x) for x in dists_ref if x != 0) if any(x != 0 for x in dists_ref) else None
        # distance to alignment ends in ref coords
        left = pos-1 - r.reference_start
        right = r.reference_end - 1 - (pos-1)
        print({
            "qname": r.query_name, "flag": r.flag, "rev": r.is_reverse,
            "start": r.reference_start+1, "end": r.reference_end,
            "dist_to_read_left": left, "dist_to_read_right": right,
            "read_len": r.query_length, "NM": r.get_tag("NM") if r.has_tag("NM") else None,
            "mate_start": (r.next_reference_start+1) if r.next_reference_start >= 0 else None,
            "tlen": r.template_length, "mapq": r.mapping_quality,
            "cigar": r.cigarstring,
        })
    print("alt reads:", len(alts))
