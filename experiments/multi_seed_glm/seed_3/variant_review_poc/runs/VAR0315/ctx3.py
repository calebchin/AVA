import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
chrom="chr19"; pos0=21712230; pos1=21712231
out={}
for name, opener in (("tumor",open_tumor),("normal",open_normal)):
    f=opener()
    # consensus per column in window from pileup
    consensus={}; depth={}
    for col in f.pileup(chrom, pos0-12, pos0+12, truncate=False, stepper="nofilter", min_baseq=0):
        c=collections.Counter()
        for r in col.pileups:
            if r.is_del or r.is_refskip: continue
            c[r.alignment.query_sequence[r.query_position].upper()]+=1
        consensus[col.reference_pos+1]=c.most_common(1)[0][0]
        depth[col.reference_pos+1]=sum(c.values())
    # per-read disagreements with consensus inside window
    rows=[]
    for r in f.fetch(chrom,pos0,pos1):
        if r.is_secondary or r.is_supplementary: continue
        q=r.query_sequence.upper()
        aligned={}
        rp=r.reference_start; qp=0
        for op,l in r.cigartuples or []:
            if op in (0,7,8):
                for k in range(l):
                    aligned[rp+k+1]=q[qp+k]
                rp+=l; qp+=l
            elif op in (2,3): rp+=l
            elif op==1: qp+=l
        is_alt = (aligned.get(pos1)=="A"); is_ref = (aligned.get(pos1)=="G" or aligned.get(pos1)=="g")
        dis=0; dislist=[]
        for gp,base in aligned.items():
            if gp==pos1: continue
            if gp in consensus and base!=consensus[gp]:
                dis+=1; dislist.append((gp,base,consensus[gp]))
        rows.append({"is_alt":is_alt,"is_ref":is_ref,"disagree":dis,"list":dislist[:4],"bq_site":None})
    f.close()
    # BQ at site for alt/ref
    bq_by={}
    for col in f.pileup(chrom,pos0,pos1,truncate=True,stepper="nofilter",min_baseq=0):
        for pr in col.pileups:
            b=pr.alignment.query_sequence[pr.query_position].upper()
            bq_by.setdefault(b,[]).append(int(pr.alignment.query_qualities[pr.query_position]))
    # depth curve
    dd=[(d,depth[d],consensus[d]) for d in sorted(depth)]
    out[name]=rows
    alts=[r for r in rows if r["is_alt"]]; refs=[r for r in rows if r["is_ref"]]
    def stat(rs): return (len(rs), round(sum(r["disagree"] for r in rs)/max(1,len(rs)),3), max([r['disagree'] for r in rs],default=0), sum(1 for r in rs if r['disagree']>=2))
    print("==",name)
    print("window depth:", {d:(v,c) for d,v,c in dd})
    print("site bq medians: ", {b:(sorted(v)[len(v)//2], len(v)) for b,v in bq_by.items()})
    print("ALT reads n/mean/max/n>=2 disagree:", stat(alts))
    print("REF reads n/mean/max/n>=2 disagree:", stat(refs))
json.dump(out,open("VAR0315_context.json","w"),indent=1)
