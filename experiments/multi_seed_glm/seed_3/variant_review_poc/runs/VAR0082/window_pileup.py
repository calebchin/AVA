import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

for name, bam in (("TUMOR", bam_access.open_tumor()), ("NORMAL", bam_access.open_normal())):
    print(f"==== {name} window 32260530-32260620 ====")
    lo = 32260529; hi = 32260620
    for pc in bam.pileup("chr9", lo, hi, stepper="samtools", min_base_quality=0, max_depth=10000):
        p = pc.reference_pos + 1
        if p < 32260530:
            continue
        cnt = {}
        fb = 0; rb = 0; fab={}, 
        from collections import defaultdict
        fwd = defaultdict(int); rev = defaultdict(int)
        fqr = []; rqr=[]
        for r in pc.pileups:
            if r.is_del or r.is_refskip:
                fwd["*"] += 0; continue
            al = r.alignment
            q = al.query_sequence[r.query_position]
            bq = al.query_qualities[r.query_position]
            if al.is_reverse:
                rev[q]+=1; rqr.append(bq)
            else:
                fwd[q]+=1; fqr.append(bq)
        s = " ".join(f"{b}:f={fwd.get(b,0)},r={rev.get(b,0)}" for b in sorted(set(list(fwd)+list(rev))))
        print(f"  {p}: fwd_baseq_med={sorted(fqr)[len(fqr)//2] if fqr else '-'} rev_baseq_med={sorted(rqr)[len(rqr)//2] if rqr else '-'}  {s}")
