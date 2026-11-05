import sys, statistics
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    ref_nm, alt_nm = [], []
    for r in fh.fetch("chr22", 48775458, 48775459):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        b = r.query_sequence[r.query_alignment_start] if r.query_sequence else None
        # base at pos
        pos = 48775459 - 1
        b = None
        for qp, rp in r.get_aligned_pairs(matches_only=False):
            if rp == pos and qp is not None:
                b = r.query_sequence[qp]
        if b is None: continue
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        (alt_nm if b == "C" else ref_nm).append((nm, b, r.mapping_quality))
    def summ(v):
        nms = [x[0] for x in v if x[0] is not None]
        return {"n": len(v), "nm_median": statistics.median(nms) if nms else None, "nm_gt5": sum(1 for n in nms if n > 5 if n is not None), "mapq_lt20": sum(1 for x in v if x[2] < 20)}
    print(name, "ref:", summ(ref_nm), "alt:", summ(alt_nm))
    fh.close()
