import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access, pysam

pos0 = 21192500
for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print("==", name)
    for r in bam.fetch("chr13", pos0, pos0+1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        # alignment-aware base at site
        base = bq = None
        for qpos, rpos2 in r.get_aligned_pairs(matches_only=True):
            if rpos2 == pos0:
                base = seq[qpos].upper(); bq = int(r.query_qualities[qpos])
        if base is None:
            # spanning deletion
            for qpos, rpos2 in r.get_aligned_pairs():
                if rpos2 == pos0 and qpos is None:
                    base = "*"
        if base == "A": continue
        print(" start=%d base=%s bq=%s mq=%d nm=%s cigar=%s" % (
            r.reference_start, base, bq, r.mapping_quality,
            r.get_tag("NM") if r.has_tag("NM") else "?", r.cigarstring))
        if base == "G":
            mm = []
            for qpos, rpos2 in r.get_aligned_pairs(matches_only=True):
                if abs(rpos2 - pos0) <= 6:
                    rb = r.get_reference_sequence()[rpos2 - r.reference_start].upper()
                    if seq[qpos].upper() != rb:
                        mm.append((rpos2 - pos0, seq[qpos].upper() + ">" + rb, "bq=%d" % int(r.query_qualities[qpos])))
            print("   mismatches within +/-6bp:", mm)
    bam.close()
