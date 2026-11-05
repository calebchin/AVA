import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr12", 130085082, "T", "C"  # 1-based
ZERO = POS - 1

for label, op in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    fh = op()
    alt_rows, ref_rows = [], []
    ctx_alt, ctx_ref = {}, {}
    for r in fh.fetch(CHROM, ZERO - 5, ZERO + 5):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        pairs = r.get_aligned_pairs(matches_only=True)
        base = None; bq = None
        for qpos, rpos in pairs:
            if rpos == ZERO:
                base = seq[qpos]; bq = qual[qpos]
                # local sequence context +/-3 bp around the site (reference coords)
                lo = max(0, qpos - 3)
                ctx_seq = seq[lo:qpos + 4]
        if base is None:
            continue
        # count other mismatches within +/-20bp of the site on this read
        near_mm = 0
        for qpos, rpos in pairs:
            if rpos is None or qpos is None:
                continue
            if abs(rpos - ZERO) <= 20 and rpos != ZERO:
                # compare to reference? we don't have ref seq; approximate via NM window instead
                pass
        row = dict(base=base, bq=int(bq), strand="+" if not r.is_reverse else "-",
                   mq=r.mapping_quality, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                   start=r.reference_start, end_dist=min(ZERO - r.reference_start,
                        (r.reference_end - 1 - ZERO) if r.reference_end else -1))
        (alt_rows if base == ALT else ref_rows).append(row)
    a = sum(1 for x in alt_rows if x["base"] == ALT)
    print(f"== {label}: alt_reads={len(alt_rows)} ref_reads={len(ref_rows)}")
    for x in alt_rows:
        print("  ALT", x)
    fh.close()