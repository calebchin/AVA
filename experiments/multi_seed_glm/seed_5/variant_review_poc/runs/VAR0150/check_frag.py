import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

pos = 79135460  # 0-based for chr2:79135461

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print("=====", name)
    for r in fh.fetch("chr2", pos - 150, pos + 150):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if r.reference_start <= pos < r.reference_end:
            seq = r.query_sequence
            qual = r.query_qualities
            idx = pos - r.reference_start
            # account for deletions roughly via cigar? simple offset via aligned blocks
            import pysam
            idx = r.get_reference_positions().index(pos)
            base = seq[idx]
            bq = qual[idx]
            if base in ("A",):
                print(f"ALT read start={r.reference_start+1} end={r.reference_end} strand={'+' if not r.is_reverse else '-'} bq={bq} mapq={r.mapping_quality} nm={r.get_tag('NM') if r.has_tag('NM') else '?'} mate={r.next_reference_start+1} fragname={r.query_name}")
    fh.close()