import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr13", 67605863, "C", "T"
ZPOS = POS - 1  # 0-based

def collect(fh, label):
    ref_nm, alt_rows = [], []
    for r in fh.fetch(CHROM, ZPOS, ZPOS + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        qpos = None
        for qp, rp in r.get_aligned_pairs(matches_only=False):
            if rp == ZPOS and qp is not None:
                qpos = qp
                break
        if qpos is None:
            # variant deleted/skipped in this read
            continue
        try:
            bq = r.query_qualities[qpos]
        except Exception:
            bq = None
        base = r.query_sequence[qpos] if r.query_sequence else None
        if base == ALT:
            alt_rows.append(dict(
                strand="-" if r.is_reverse else "+",
                bq=bq, mapq=r.mapping_quality, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                qpos=qpos, rlen=r.query_alignment_length,
                start=r.reference_start, end=r.reference_end,
                mpos=r.next_reference_start,
                dist_from_start=qpos, dist_from_end=r.query_alignment_length - 1 - qpos,
                num_mismatch=r.get_tag("NM") if r.has_tag("NM") else 0,
                cigar=r.cigarstring,
            ))
        elif base == REF and bq is not None and bq >= 20:
            nm = r.get_tag("NM") if r.has_tag("NM") else None
            if nm is not None:
                ref_nm.append(nm)
    print(f"== {label} ==")
    if ref_nm:
        print("ref reads NM: med=%s mean=%.2f max=%s (n=%d)" % (
            statistics.median(ref_nm), statistics.mean(ref_nm), max(ref_nm), len(ref_nm)))
    for row in alt_rows:
        print("ALT read:", row)
    return alt_rows

t = collect(open_tumor(), "TUMOR")
n = collect(open_normal(), "NORMAL")

# For each tumor alt read: count mismatches seen directly in its MD/CIGAR and check
# whether other tumor reads sharing the same start position show the same errors (recurrent-error check).
for row in t:
    pass
