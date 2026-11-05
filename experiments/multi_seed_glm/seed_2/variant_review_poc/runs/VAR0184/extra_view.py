import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr2", 227732226, "G", "T"  # 1-based; 0-based pos=227732225

def stats(reads):
    nms = []
    baseq_alt = []
    mq = []
    for r in reads:
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if nm is not None:
            nms.append(nm)
        mq.append(r.mapping_quality)
    return nms, mq

out = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    pileup_col = f.pileup(CHROM, POS - 1, POS, truncate=True, min_base_quality=0,
                          stepper="nofilter", max_depth=10000)
    ref_reads, alt_reads = [], []
    for p in pileup_col:
        if p.reference_pos != POS - 1:
            continue
        for pr in p.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            r = pr.alignment
            if r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            b = pr.alignment.query_sequence[pr.query_position]
            if b == ALT:
                alt_reads.append(r)
            elif b == REF:
                ref_reads.append(r)
    nms_ref, mq_ref = stats(ref_reads)
    nms_alt, mq_alt = stats(alt_reads)
    # neighbor context: count non-ref bases in a +/-10bp window per read (ref+alt reads)
    win = 10
    extra_mm_window = []
    for pr_holder_reads, bases in ((ref_reads, REF), (alt_reads, ALT)):
        pass
    def window_mm(r):
        d = r.get_aligned_pairs(matches_only=True)
        cnt = 0
        for qp, rp in d:
            if abs((rp + 1) - POS) <= win:
                if r.query_sequence[qp] != REF:
                    cnt += 1
        return cnt
    ref_win = [window_mm(r) for r in ref_reads]
    alt_win = [window_mm(r) for r in alt_reads]
    out[name] = {
        "ref_n": len(ref_reads),
        "ref_nm_median": statistics.median(nms_ref) if nms_ref else None,
        "ref_nm_mean": round(statistics.fmean(nms_ref), 3) if nms_ref else None,
        "ref_nm_max": max(nms_ref) if nms_ref else None,
        "ref_frac_nm_gt1": round(sum(1 for n in nms_ref if n > 1) / len(nms_ref), 3) if nms_ref else None,
        "alt_n": len(alt_reads),
        "alt_nm_list": nms_alt,
        "ref_window_extra_nonref_mm_median": statistics.median(ref_win) if ref_win else None,
        "ref_frac_window_has_nonref": round(sum(1 for c in ref_win if c > 0) / len(ref_win), 3) if ref_win else None,
        "alt_window_extra_nonref_list": alt_win,
        "ref_mq_median": statistics.median(mq_ref) if mq_ref else None,
        "alt_starts": sorted(r.reference_start for r in alt_reads),
    }
    f.close()

print(json.dumps(out, indent=1))