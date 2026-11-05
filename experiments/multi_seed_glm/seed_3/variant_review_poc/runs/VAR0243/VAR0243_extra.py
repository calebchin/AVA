import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr20", 40726689, "C", "T"
idx0 = POS - 1

def audit(path_open, label):
    print(f"== {label} ==")
    for r in path_open().fetch(CHROM, idx0, idx0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapq < 1:
            continue
        # find offset of the variant base within the read
        seq = r.query_sequence
        quals = r.query_qualities
        qual_align = r.get_forward_qualities() if quals is not None else None
        pos = 0
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == idx0:
                pos = qp
                break
        else:
            continue
        base = seq[pos].upper() if seq else "?"
        q = quals[pos] if quals else -1
        left = max(0, pos - 6)
        ctx = seq[left:pos + 7].upper()
        from_end_left = pos            # distance from read 5' start
        from_end_right = (r.query_alignment_end - pos) if False else None
        # actual aligned-length distance from right end
        alen = r.query_alignment_end - r.query_alignment_start
        from_end_r = alen - pos - 1
        side = "LEFT(5')" if pos < alen / 2 else "RIGHT(3')"
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        print(f"  {base} {REF}>{ALT}:q={q} strand={'+' if not r.is_reverse else '-'} "
              f"start={r.reference_start} endL={from_end_left} endR={from_end_r} side={side} "
              f"NM={nm} clipL={r.query_alignment_start} clipR={(len(seq) if seq else 0) - r.query_alignment_end} "
              f"ctx={ctx} name={r.query_name}")

audit(open_tumor, "TUMOR")
audit(open_normal, "NORMAL")