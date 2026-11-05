import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

pos = 17903637  # 0-based for 1-based 17903638
for label, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print("=== %s ===" % label)
    for r in fh.fetch("chr17", pos, pos + 1):
        if r.mapping_quality == 0:
            pass
        # report reads overlapping the site
        base = None
        seq = r.query_alignment_sequence
        if seq is None:
            continue
        # get base at pos
        try:
            qpos = r.get_reference_positions(full_length=False)
        except Exception:
            qpos = None
        idx = None
        if qpos:
            for i, refp in enumerate(qpos):
                if refp == pos:
                    idx = i
                    break
        else:
            idx = pos - r.reference_start
            if idx < 0 or idx >= len(seq):
                idx = None
        if idx is not None:
            base = seq[idx]
            bq = r.query_qualities[idx] if r.query_qualities else None
        else:
            bq = None
        print("read=%s flag=%d strand=%s mq=%d start=%d cigartags=%s base=%s bq=%s nm=%s dup=%s mate_start=%s supp=%s sec=%s" % (
            r.query_name, r.flag, "-" if r.is_reverse else "+", r.mapping_quality,
            r.reference_start, r.cigarstring, base, bq,
            r.get_tag("NM") if r.has_tag("NM") else None,
            r.is_duplicate, r.next_reference_start, r.is_supplementary, r.is_secondary))
    fh.close()