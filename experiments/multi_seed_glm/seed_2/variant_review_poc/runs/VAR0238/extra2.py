import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor
CHROM="chr14"; POS0=94761505
out={}
bam=open_tumor()
for p in range(POS0-60, POS0+61):
    counts={}
    for col in bam.pileup(CHROM, p, p+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=13, ignore_overlaps=False):
        if col.reference_pos != p: continue
        for pr in col.pileups:
            a=pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail: continue
            if pr.query_position is None or a.query_sequence is None: continue
            b=a.query_sequence[pr.query_position].upper()
            counts[b]=counts.get(b,0)+1
    out[p+1]=counts
bam.close()
# A read carrying a T>C variant read will show C here; elsewhere, look for positions with mixed consensus (minor-allele style counts)
summary=[]
for p,c in sorted(out.items()):
    tot=sum(c.values())
    minors=sorted(((b,n) for b,n in c.items() if n<=0.5*tot), key=lambda x:-x[1])
    if len(minors)>=1 and minors[0][1]>=5:
        summary.append({"pos":p,"total":tot,"counts":c})
print(json.dumps(summary, indent=2))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0238/extra_features2.json","w") as fh:
    json.dump({"mixed_positions":summary,"full_counts":out}, fh, indent=2)
