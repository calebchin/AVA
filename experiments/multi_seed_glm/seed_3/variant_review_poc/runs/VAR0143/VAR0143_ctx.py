import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

pos0 = 121239329 - 1

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print("=====", name)
    # alt reads detail: print full query base at site and neighbors, plus bases read
    for r in fh.fetch("chr8", pos0, pos0+1):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate: continue
        qpos = r.get_reference_positions().index(pos0) if pos0 in r.get_reference_positions() else None
        if qpos is None: continue
        seq = r.query_sequence
        qual = r.query_qualities
        ctx = seq[max(0,qpos-8):qpos+9]
        print(f"ALTREAD start={r.reference_start} strand={'+' if not r.is_reverse else '-'} bq={qual[qpos]} meanq={sum(qual)/len(qual):.1f} end_dist_f={len(seq)-1-qpos} s={seq[qpos]} ctx={ctx} all_mm_bqs={[q for qq,b,q in zip(qual, seq, range(len(seq)))]}")
    # consensus context
    cols = {}
    for pc in fh.pileup("chr8", pos0-12, pos0+13, truncate=False, stepper="nofilter", min_base_quality=0):
        counts = {}
        plups = pc.pileups
        for pr in plups:
            if pr.is_refskip or pr.is_del: continue
            b = pr.alignment.query_sequence[pr.query_position]
            counts[b] = counts.get(b,0)+1
        cols[pc.reference_pos] = counts
    ctx = "".join(max(cols.get(p,{}), key=(cols.get(p) or {'N':0}).get) for p in range(pos0-10, pos0+11))
    print("consensus context (-10..+10, site center):", ctx)
    print("site pileup:", cols.get(pos0))
