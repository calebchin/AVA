import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr18", 54239110  # 0-based
ALT = "T"
WIN = 60
def qpos_at_site(read):
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == POS:
            return qp
    return None
def analyze(name, fh):
    fwd_alt = rev_alt = fwd_tot = rev_tot = 0
    alt_reads = []
    for read in fh.fetch(CHROM, POS - WIN, POS + WIN):
        if read.mapping_quality < 20 or read.is_duplicate:
            continue
        qpos = qpos_at_site(read)
        if qpos is None:
            continue
        seq, qual = read.query_sequence, read.query_qualities
        base = seq[qpos]
        if read.is_forward:
            fwd_tot += 1
        else:
            rev_tot += 1
        if base == ALT:
            if read.is_forward: fwd_alt += 1
            else: rev_alt += 1
            end_dist = min(qpos, read.query_length - 1 - qpos)
            nm = read.get_tag("NM") if read.has_tag("NM") else -1
            lowq15 = sum(1 for i in range(max(0, qpos-15), min(read.query_length, qpos+16)) if qual[i] < 20)
            mism_ctx = []
            for qp2, rp2 in read.get_aligned_pairs(matches_only=True):
                pass
            ctx = seq[max(0,qpos-6):qpos].lower() + "[" + base + "]" + seq[qpos+1:qpos+6]
            alt_reads.append(dict(start=read.reference_start+1, fwd=read.is_forward, bq=int(qual[qpos]),
                                  end_dist=end_dist, nm=nm, ctx=ctx, lowq_within15=lowq15,
                                  next_start=(read.next_reference_start+1 if read.next_reference_start is not None else None),
                                  tlen=read.template_length, mate_reverse=read.mate_is_reverse))
    print(f"== {name}: fwd_tot={fwd_tot} rev_tot={rev_tot} alt_fwd={fwd_alt} alt_rev={rev_alt}")
    for a in sorted(alt_reads, key=lambda d: d['start']):
        print("   alt:", a)
analyze("TUMOR", open_tumor())
analyze("NORMAL", open_normal())
