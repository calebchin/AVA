import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos = "chr11", 70349167  # 1-based
for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print("=== %s ===" % name)
    for r in fh.fetch(chrom, pos - 1, pos):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        # find offset of pos within read
        ref_positions = r.get_reference_positions(full_length=True)
        qpos = None
        for i, rp in enumerate(ref_positions):
            if rp == pos - 1:
                qpos = i
                break
        if qpos is None:
            print("skip del/skip覆盖 read", r.query_name[:20])
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        base = seq[qpos]
        bq = quals[qpos]
        # quality profile around the site: mean bq +-10bp
        lo, hi = max(0, qpos - 10), min(len(quals), qpos + 11)
        window = quals[lo:hi]
        end_dist = min(qpos, len(seq) - 1 - qpos)
        if base != "A":
            continue
        # show base context in read and where mismatches fall (qualitative, from CIGAR/NM only)
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        print("ALT read %s start=%d end_dist=%d bq=%d bqWin(mean/med)=%.1f/%.0f nm=%s cig=%s clip=%d/%d" % (
            r.query_name[:24], r.reference_start, end_dist, bq,
            sum(window)/len(window), sorted(window)[len(window)//2], nm,
            r.cigarstring, r.query_alignment_start, len(seq) - r.query_alignment_end))
        # list positions in read with bq < 20
        low = [(i, quals[i]) for i in range(len(quals)) if quals[i] < 20]
        print("  lowBQ idx:", low[:12], "readlen=%d readenddist(pos)=%d" % (len(seq), end_dist))