import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

pos0 = 121239329 - 1
for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print("=====", name)
    nalt = 0
    for r in fh.fetch("chr8", pos0, pos0+1):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate: continue
        rp = r.get_reference_positions()
        if pos0 not in rp: continue
        qpos = rp.index(pos0)
        seq = r.query_sequence; qual = r.query_qualities
        b = seq[qpos]
        if b == 'T':
            nalt += 1
            ctx = seq[max(0,qpos-8):qpos+9]
            print(f"alt: start={r.reference_start} strand={'+' if not r.is_reverse else '-'} mapq={r.mapping_quality} NM={r.get_tag('NM')} bq={qual[qpos]} fwd-end-dist={len(seq)-1-qpos} rev-end-dist={qpos} ctx={ctx} cigar={r.cigarstring}")
    print("alt reads:", nalt)
