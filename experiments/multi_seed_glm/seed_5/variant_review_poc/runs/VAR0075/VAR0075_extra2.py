import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access, pysam
CHROM, POS0 = "chr7", 86834577-1

def offs(rows, base):
    sel = [r for r in rows if r["base"]==base and not r["dup"] and not r["sec"]]
    fr = [r["readlen"]-1-r["qpos"] for r in sel if r["qpos"] is not None]
    return sorted(fr)

for label, bam in [("TUMOR", bam_access.open_tumor()), ("NORMAL", bam_access.open_normal())]:
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            a = pr.alignment
            r = dict(base=None, qpos=None, readlen=None, start=int(a.reference_start), refend=int(a.reference_end or 0),
                     strand=("-" if a.is_reverse else "+"), mapq=int(a.mapping_quality),
                     dup=bool(a.is_duplicate), sec=bool(a.is_secondary or a.is_supplementary))
            if pr.query_position is not None and a.query_sequence is not None:
                r["base"]=a.query_sequence[pr.query_position].upper(); r["qpos"]=int(pr.query_position); r["readlen"]=len(a.query_sequence)
            rows.append(r)
    print(f"== {label}")
    prim=[r for r in rows if not r["dup"] and not r["sec"] and r["base"]]
    from collections import Counter
    c=Counter(r["base"] for r in prim)
    print("   base counts:", dict(c))
    for b,_ in c.most_common(2):
        fr=[r["readlen"]-1-r["qpos"] for r in prim if r["base"]==b]
        print(f"   base {b}: n={len(fr)} from_right mins: {sorted(fr)[:6]} ... max={max(fr)} median={sorted(fr)[len(fr)//2]} frac<=40: {sum(1 for x in fr if x<=40)}/{len(fr)}")
    # refend clustering for alt vs ref
    for b in ("C","A"):
        ends=[r["refend"] for r in prim if r["base"]==b]
        if ends: print(f"   base {b}: refend range {min(ends)}-{max(ends)} distinct={len(set(ends))} over n={len(ends)}")
    # scan neighbor pos 86834601
    NPOS = 86834601-1
    for col in bam.pileup(CHROM, NPOS, NPOS+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != NPOS: continue
        cc=Counter(); bqs={}
        for pr in col.pileups:
            a=pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary: continue
            if pr.query_position is None or a.query_sequence is None: continue
            b=a.query_sequence[pr.query_position].upper()
            cc[b]+=1
            bqs.setdefault(b,[]).append(int(a.query_qualities[pr.query_position]) if a.query_qualities else None)
        print(f"   neighbor 86834601: counts={dict(cc)} alt_bq_median={sorted(bqs.get('T',[]) or [])}")
    bam.close()
