import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from collections import Counter
import pysam
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = "chr7", 130174400, "G", "A"
zero_pos = pos - 1

for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    fh = opener()
    print("=== ", label)
    for col in fh.pileup(chrom, zero_pos, zero_pos + 1, truncate=True, stepper="nofilter", max_depth=10000):
        for pread in col.pileups:
            r = pread.alignment
            if r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            qpos = pread.query_position
            if qpos is None:
                continue
            seq = r.query_sequence
            qual = r.query_qualities
            base = seq[qpos]
            if base != alt:
                continue
            read_len = r.infer_read_length()
            cig = r.cigartuples or []
            has_indel = any(op in (1, 2) for op, ln in cig)
            print(f"  strand={'-' if r.is_reverse else '+'} bq={int(qual[qpos])} mq={r.mapping_quality} "
                  f"readlen={read_len} pos_in_read={qpos} end_dist={min(qpos, read_len-1-qpos)} "
                  f"NM={r.get_tag('NM') if r.has_tag('NM') else None} indel_in_read={has_indel} "
                  f"proper={r.is_proper_pair} tlen={r.template_length} start={r.reference_start}")
    fh.close()
print("done")