import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
POS = 87671431  # 0-based
def analyze(handle, name, alt_frac_limit=None):
    ref_nm, alt_nm = [], []
    ref_end, alt_end = [], []
    alt_fwd = alt_rev = 0
    n_alt = 0
    for r in handle.fetch("chr1", POS, POS+1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence; qual = r.query_qualities
        if seq is None: continue
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        start = r.reference_start; end = r.reference_end
        base_seq = None
        for qpos, refpos in r.get_aligned_pairs(matches_only=True):
            if refpos == POS:
                base_seq = (seq[qpos], qual[qpos])
        if base_seq is None: continue
        if refpos_ok := (base_seq[0].upper() == "T"):
            n_alt += 1
            alt_nm.append(nm if nm is not None else -1)
            alt_end.append(min(POS - start, (end-1) - POS))
            if r.is_reverse: alt_rev += 1
            else: alt_fwd += 1
        elif base_seq[0].upper() == "A":
            ref_nm.append(nm if nm is not None else -1)
            ref_end.append(min(POS - start, (end-1) - POS))
    print(f"== {name} ==")
    if ref_nm:
        print(f"REF n={len(ref_nm)} NM med={statistics.median(ref_nm)} mean={sum(ref_nm)/len(ref_nm):.2f} NM<=1 count={sum(1 for x in ref_nm if x<=1)}")
    if alt_nm:
        print(f"ALT n={len(alt_nm)} NM={alt_nm} end_dists={alt_end} fwd={alt_fwd} rev={alt_rev}")

analyze(open_tumor(), "TUMOR")
analyze(open_normal(), "NORMAL")
