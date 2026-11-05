import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
chrom="chr19"; pos0=21712230; pos1=21712231
out={}
for name, opener in (("tumor",open_tumor),("normal",open_normal)):
    f=opener()
    genome_ref=f.get_reference_sequence(chrom).upper()
    pile=[]
    for col in f.pileup(chrom, pos0-12, pos0+12, truncate=False, stepper="nofilter", min_baseq=0):
        counts={}
        for r in col.pileups:
            if r.is_del or r.is_refskip: continue
            b=r.alignment.query_sequence[r.query_position].upper()
            counts[b]=counts.get(b,0)+1
        pile.append({"ref1based":col.reference_pos+1,"counts":counts})
    extras=[]
    for r in f.fetch(chrom,pos0,pos1):
        if r.is_secondary or r.is_supplementary: continue
        q=r.query_sequence.upper()
        mism=[]
        rp=r.reference_start; qp=0
        for op,l in r.cigartuples or []:
            if op in (0,7,8):
                for k in range(l):
                    gp=rp+k
                    if 0<=gp<len(genome_ref):
                        qb=q[qp+k]
                        if qb!=genome_ref[gp]:
                            mism.append((gp+1,qb))
                rp+=l; qp+=l
            elif op in (2,3):
                rp+=l
            elif op==1:
                qp+=l
        others=[m for m in mism if m[0]!=pos1]
        extras.append({"is_alt_read": any(m[0]==pos1 for m in mism),
                       "other_mismatch_count": len(others),
                       "other_mism": others[:5]})
    f.close()
    out[name]={"pileup":pile,"per_read":extras}
    print("==",s if False else name)
    for p in pile:
        if p["ref1based"] in (21712229,21712230,21712231,21712232):
            print(p)
    alt_rows=[e for e in extras if e["is_alt_read"]]
    print("n_reads:",len(extras),"n_alt:",len(alt_rows))
    print("alt-read other mismatches mean/max:", round(sum(e["other_mismatch_count"] for e in alt_rows)/max(1,len(alt_rows)),3), max([e['other_mismatch_count'] for e in alt_rows], default=0))
    # how many alt reads carry >=1 other mismatch nearby
    print("alt reads with >=1 other nearby mismatch:", sum(1 for e in alt_rows if e["other_mismatch_count"]>0))
json.dump(out, open("VAR0315_context.json","w"), indent=1)
