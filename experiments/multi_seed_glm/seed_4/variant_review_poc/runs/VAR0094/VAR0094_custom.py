import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr3", 10018522, "T", "C"  # 0-based pos for pysam

def view(handle, label):
    print("=" * 20, label, "=" * 20)
    for r in handle.fetch(CHROM, POS, POS + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 1:
            continue
        aln = r.get_aligned_pairs(matches_only=False)
        qpos = None
        for qp, rp in aln:
            if rp == POS:
                qpos = qp
                break
        if qpos is None:
            continue
        base = r.query_sequence[qpos]
        bq = r.query_qualities[qpos]
        # which end?
        d5 = qpos                       # bases from 5' start of read (0-based)
        d3 = len(r.query_sequence) - 1 - qpos
        qs = r.query_sequence
        bqs = list(r.query_qualities)
        lo = max(0, qpos - 6); hi = min(len(qs), qpos + 7)
        bqs_lo = max(0, qpos - 24); qqs_hi = min(len(qs), qpos + 25)
        ctx = qs[lo:hi]
        ctxq = bqs[lo:hi]
        print(f"{label} base={base} bq={bq} strand={'-' if r.is_reverse else '+'} mq={r.mapping_quality} "
              f"d5={d5} d3={d3} len={len(r.query_sequence)} start={r.reference_start} "
              f"nm={r.get_tag('NM') if r.has_tag('NM') else '?'} "
              f"ctx5={qs[max(0,qpos-10):qpos+1]} {qs[qpos]} {qs[qpos+1:qpos+11]} "
              f"qprofile[-24..+24 from pos]={bqs[bqs_lo:qqs_hi]}")
        # mismatches near end
        pairs = r.get_aligned_pairs(matches_only=True)
        mism = []
        for qp, rp in pairs:
            if qp is None: continue
            if r.query_sequence[qp].upper() != r.get_forward_sequence()[qp].upper() and abs(rp - POS) <= 10:
                pass
        # count reads
    # aggregate counts
    tot = 0; alt = 0
    for r in handle.fetch(CHROM, POS, POS + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        tot += 1
    print(f"{label} primary reads fetching pos: {tot}")

view(open_tumor(), "TUMOR")
view(open_normal(), "NORMAL")