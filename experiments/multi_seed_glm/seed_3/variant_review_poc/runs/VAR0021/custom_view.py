import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

chrom, pos1, ref, alt = "chr12", 3563112, "T", "A"
p0 = pos1 - 1
bt = bam_access.open_tumor()

ref_nms, ref_len, ref_bq_at_site = [], [], []
for r in bt.fetch(chrom, p0, pos1):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    if r.mapping_quality < 1:
        continue
    qpos = r.query_alignment_start + max(0, r.reference_start and 0)
    seq = r.query_sequence
    # find index of site in read
    idx = None
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == p0:
            idx = qp
    if idx is None:
        continue
    ref_len.append(r.infer_query_length())
    ref_nms.append(r.get_tag("NM") if r.has_tag("NM") else None)
    ref_bq_at_site.append(r.query_qualities[idx])

site = chrom, p0
print("REF-read NM: n=%d median=%s mean=%.2f max=%s" % (len(ref_nms), st.median(ref_nms), st.mean(ref_nms), max(ref_nms)))
print("REF-read lengths: min=%s max=%s" % (min(ref_len), max(ref_len)))
print("REF-read site BQ: median=%s mean=%.2f min=%s" % (st.median(ref_bq_at_site), st.mean(ref_bq_at_site), min(ref_bq_at_site)))

# alt reads detail: print read lengths, full NM, CIGAR, mismatches near site
print("\nALT read detail:")
for r in bt.fetch(chrom, p0, pos1):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    idx = None
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == p0:
            idx = qp
    if idx is None or r.query_sequence[idx] != alt:
        continue
    nm_tag = r.get_tag("NM") if r.has_tag("NM") else None
    # positions of mismatches relative to site
    md = r.get_tag("MD") if r.has_tag("MD") else None
    print("start=%d strand=%s len=%d bq=%d nm=%s md=%s cigar=%s end_dist_calc=%s" % (
        r.reference_start, "-" if r.is_reverse else "+", r.infer_query_length(),
        r.query_qualities[idx], nm_tag, md, r.cigarstring,
        None))
    # mismatch positions relative to site
    mm_rel = []
    for qp, rp, base in r.get_aligned_pairs(with_seq=True):
        if rp is None or qp is None: continue
        rb = base.upper()
        if rb not in ("A","C","G","T","N"): continue
        qb = r.query_sequence[qp]
        if qb.upper() != rb:
            mm_rel.append(rp - p0)
    print("   mismatch offsets rel to site (ref-coord):", mm_rel)

# local sequence context +/-10 bp
ref_seq = bt.references and None
print("\nContext (reference, pos1-10..pos1+10):")
for r in bt.fetch(chrom, pos1, pos1+1):
    pass
