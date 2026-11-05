import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 123356173  # 1-based
W = 30

def profile(handle):
    counts = {"tumor_at_site": 0, "mismatch_per_read": [], "neighbor_mm": 0, "other_base_ata": 0}
    pos0 = POS - 1
    for r in handle.fetch("chr8", pos0 - W, pos0 + W):
        if r.is_unmapped: continue
        seq = r.query_sequence
        if seq is None: continue
        if r.reference_start <= pos0 < r.reference_end:
            counts["tumor_at_site"] += 1
            # count mismatches vs reference via aligned pairs
    return counts

for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    af = opener()
    pos0 = POS - 1
    at_site = 0; per_read_mm = []; alt_reads_mm_elsewhere = []
    for r in af.fetch("chr8", pos0 - 1, pos0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        if r.reference_start <= pos0 < r.reference_end:
            at_site += 1
            off = pos0 - r.reference_start
            seq = r.query_sequence; qs = r.query_qualities
            cigar = r.cigartuples
            # map query offset through cigar
            qo = 0; ro = r.reference_start; qoff = None
            for op, ln in cigar:
                if op in (0, 7, 8):
                    if ro <= pos0 < ro + ln:
                        qoff = qo + (pos0 - ro)
                    qo += ln; ro += ln
                elif op in (1, 4):
                    qo += ln
                elif op == 2:
                    ro += ln
            if qoff is None: continue
            base = seq[qoff] if qoff < len(seq) else None
            # mismatches elsewhere in read (count non-M ops as NM contributions ignored);
            # compare all M bases to reference is not possible w/o ref; instead use NM tag minus 1 if base differs from ref-matching assumption
            nm = r.get_tag("NM") if r.has_tag("NM") else None
            if base == "A":
                alt_reads_mm_elsewhere.append((nm, qs[qoff] if qs else None))
    print(f"{label}: primary reads covering site={at_site}; alt(A) reads with NM,BQ={alt_reads_mm_elsewhere}")
    af.close()
