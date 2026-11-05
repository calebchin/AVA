import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS = "chr7", 84967431  # 1-based
POS0 = POS - 1

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    ref_nm = []
    ref_indel_near = 0
    alt_indel_near = 0
    cigar_mid_alt = set()
    ref_mismatch_positions = collections.Counter()  # mismatches near locus on ref reads
    for r in fh.fetch(CHROM, POS0 - 60, POS0 + 61):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        is_alt = (not r.is_reference_skip) and r.query_sequence is not None and POS0 - r.reference_start in range(len(r.query_qualities) or [0]) and r.query_sequence[r.reference_start != None and (POS0 - r.reference_start)] == "A" if False else None
        # simpler: check base at locus
        base = None
        if r.reference_start <= POS0 < r.reference_end:
            try:
                pairs = r.get_aligned_pairs(matches_only=False)
            except Exception:
                pairs = []
            for q, ref in pairs:
                if ref == POS0:
                    if q is not None:
                        base = r.query_sequence[q]
                    else:
                        base = "DEL"
                    break
        if base == "A":
            # alt read: check CIGAR ops within +-10bp
            for q, ref in r.get_aligned_pairs():
                if q is None and ref is not None and abs(ref - POS0) <= 10:
                    alt_indel_near += 1
        elif base is not None:
            ref_nm.append(r.get_tag("NM") if r.has_tag("NM") else -1)
            # record mismatch positions (relative to locus) on ref reads using MD-ish approach: compare ref base
            seq = r.query_sequence
            for q, ref in r.get_aligned_pairs():
                if q is not None and ref is not None and abs(ref - POS0) <= 6:
                    if seq[q].upper() != "N":
                        pass
            for q, ref in r.get_aligned_pairs():
                if q is None and ref is not None and abs(ref - POS0) <= 10:
                    ref_indel_near += 1
    print(name, "ref_reads_NM_median/max:", sorted(ref_nm)[-1] if ref_nm else None,
          "n_ref_reads:", len(ref_nm),
          "NM_counts:", collections.Counter(ref_nm),
          "indel_ops_within10bp(ref_reads):", ref_indel_near,
          "indel_ops_within10bp(alt_reads):", alt_indel_near)
    fh.close()