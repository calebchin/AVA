import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 22253328, "C", "A"
pos0 = POS - 1

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    nms_ref, nms_alt, bqs_ref, bqs_alt = [], [], [], []
    for r in fh.fetch(CHROM, pos0, pos0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        if not (r.reference_start <= pos0 < r.reference_end):
            continue
        qpos = None
        try:
            for qp, rp in r.get_aligned_pairs():
                if rp == pos0:
                    qpos = qp
                    break
        except Exception:
            pass
        if qpos is None:
            continue
        seq = r.query_sequence
        bq = r.query_qualities[qpos]
        nm = r.get_tag("NM") if r.has_tag("NM") else -1
        base = seq[qpos]
        if base == REF:
            nms_ref.append(nm); bqs_ref.append(bq)
        elif base == ALT:
            nms_alt.append(nm); bqs_alt.append(bq)
    print(f"{name}: ref n={len(nms_ref)} NM mean={statistics.mean(nms_ref):.2f} med={statistics.median(nms_ref)} max={max(nms_ref)} dist={sorted(nms_ref)[-8:] if nms_ref else []}")
    print(f"{name}: alt n={len(nms_alt)} NM dist={sorted(nms_alt)} alt_bqs={sorted(bqs_alt)} ref_bq_min={min(bqs_ref) if bqs_ref else None}")
    # local context bases (pileup consensus ±5bp)
    ctx = []
    for p in range(pos0 - 5, pos0 + 6):
        counts = {}
        for r in fh.fetch(CHROM, p, p + 1):
            if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
                continue
            try:
                pairs = dict((rp, qp) for qp, rp in r.get_aligned_pairs() if rp is not None and qp is not None)
            except Exception:
                continue
            if p in pairs:
                b = r.query_sequence[pairs[p]]
                counts[b] = counts.get(b, 0) + 1
        best = max(counts.items(), key=lambda kv: kv[1]) if counts else ("-", 0)
        ctx.append(f"{p - pos0:+d}:{best[0]}{'' if p == pos0 else ''}") if p == pos0 else ctx.append(f"{p-pos0:+d}:{best[0]}")
    print(f"{name}: context(consensus,-5..+5)={ctx}")