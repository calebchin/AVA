import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam
chrom="chr19"; pos=21712230  # 0-based
out={"tumor":{}, "normal":{}}
for name, opener in (("tumor",open_tumor),("normal",open_normal)):
    f=opener()
    pile=[]
    for col in f.pileup(chrom, pos-12, pos+12, truncate=False, stepper="nofilter", min_baseq=0):
        refpos=col.reference_pos
        counts={}
        for r in col.pileups:
            if r.is_del or r.is_refskip: continue
            b=r.alignment.query_sequence[r.query_position].upper() if r.query_position is not None else "N"
            counts[b]=counts.get(b,0)+1
        pile.append({"ref1based":refpos+1,"counts":counts})
    # also per-alt-read extra mismatches within 15bp window
    extras=[]
    for r in f.fetch(chrom,pos,pos+1):
        q=r.query_sequence; qpos=r.query_alignment_start
        # map read onto reference via cigartuples
        mism=[]
        rp=r.reference_start
        qp=0
        for op,l in r.cigartuples or []:
            if op in (0,7,8):
                ref=r.get_reference_sequence()
                for k in range(l):
                    if rp+k>=pos-15 and rp+k<=pos+15:
                        qb=q[qp+k].upper()
                        if qb and ref and qb!=ref[rp+k].upper():
                            mism.append((rp+k+1,qb))
                rp+=l; qp+=l
            elif op in (2,3):
                rp+=l
            elif op==1:
                qp+=l
        if any(b for b,p in mism if p==pos+1):
            pass
        others=[m for m in mism if m[0]!=pos+1]
        extras.append({"name":r.query_name if not r.is_secondary else "sec","is_alt_read":any(m[0]==pos+1 for m in mism),"other_mismatch_count":len(others),"other_mism_pos":others[:4]})
    f.close()
    out[name]={"pileup":pile,"per_read_window_mismatches":extras}
json.dump(out, open("VAR0315_context.json","w"), indent=1)
for s in ("tumor","normal"):
    print("==",s)
    for p in out[s]["pileup"]:
        if p["ref1based"] in (21712229,21712230,21712231,21712232):
            print(p)
    oc=[r["other_mismatch_count"] for r in out[s]["per_read_window_mismatches"]]
    import statistics
    print("reads:",len(oc),"other_mismatch mean/max:", round(sum(oc)/len(oc),2), max(oc))
