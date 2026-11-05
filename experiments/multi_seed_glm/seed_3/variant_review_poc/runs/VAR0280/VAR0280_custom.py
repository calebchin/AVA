import sys, pysam, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr11", 1690549, "C", "G"
POS0 = POS - 1  # 0-based

def window_profile(handle, sample):
    # 0-based window [POS0-10, POS0+10]
    w0, w1 = POS0 - 10, POS0 + 10
    counts = collections.Counter()
    per_pos = {p: {"fwd": collections.Counter(), "rev": collections.Counter()} for p in range(w0, w1 + 1)}
    for r in handle.fetch(CHROM, w0, w1 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if w0 <= rpos <= w1:
                base = seq[qpos]
                b = base if base in "ACGT" else "N"
                per_pos[rpos]["fwd" if not r.is_reverse else "rev"][b] += 1
                if rpos == POS0:
                    counts[(b, "fwd" if not r.is_reverse else "rev")] += 1
    print(f"=== {sample} ===")
    for p in sorted(per_pos):
        c = per_pos[p]
        tot_f = sum(c["fwd"].values()); tot_r = sum(c["rev"].values())
        if tot_f + tot_r == 0:
            continue
        def fmt(counter, tot):
            if tot == 0:
                return "-"
            return ",".join(f"{b}:{n}/{tot}" for b, n in counter.most_common(3))
        marker = " <-- SITE" if p == POS0 else ""
        print(f"  pos={p+1} fwd[{fmt(c['fwd'], tot_f)}] rev[{fmt(c['rev'], tot_r)}]{marker}")

def alt_read_detail(handle, sample):
    print(f"--- {sample} ALT reads detail ---")
    for r in handle.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        qpos = rpos = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qpos, rpos = qp, rp
                break
        if qpos is None:
            continue
        if seq[qpos] == ALT:
            print(f"  {r.query_name} start={r.reference_start+1} len={r.query_alignment_length} cigar={r.cigarstring} "
                  f"mapq={r.mapping_quality} end_dist_right={r.query_alignment_end - 1 - qpos if (r.is_reverse and False) else (r.infer_query_length() - 1 - qpos if r.infer_query_length() else '?')} "
                  f"is_rev={r.is_reverse} mate_chr_ref={r.next_reference_start+1} prox=False")
            # distance to nearest aligned end on actual alignment
            adist_left = qpos - r.query_alignment_start
            adist_right = r.query_alignment_end - 1 - qpos
            print(f"    aligned_end_dist left={adist_left} right={adist_right} qual={qual[qpos]}")

for h, s in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    window_profile(h, s)
    alt_read_detail(h, s)
    h.close()