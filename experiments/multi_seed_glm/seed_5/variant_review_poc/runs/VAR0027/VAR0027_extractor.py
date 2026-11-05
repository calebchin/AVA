import sys, os, json, math, statistics
SCRIPTS="/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
from bam_access import open_tumor, open_normal
import pysam

CHROM="chr14"; POS=52812075; POS0=POS-1; REF="C"; ALT="T"
W=120
out={}

def mismatches(aln):
    """list of (refpos1based, refbase, readbase, bq) for non-ref bases in read"""
    res=[]
    apile = aln.get_aligned_pairs(with_seq=True)
    seq=aln.query_sequence; qu=aln.query_qualities
    for p in apile:
        if p[0] is None or p[1] is None: continue
        rp=p[1]+1
        if p[2].upper()!=seq[p[0]].upper():
            res.append((rp,p[2].upper(),seq[p[0]],qu[p[0]]))
    return res

for name, opener in (("tumor",open_tumor),("normal",open_normal)):
    bam=opener()
    reads=[r for r in bam.fetch(CHROM, POS0, POS0+1) if not r.is_unmapped]
    prim=[r for r in reads if not (r.is_secondary or r.is_supplementary or r.is_duplicate)]
    site=[]
    for r in prim:
        ap=r.get_aligned_pairs()
        qb=None;bq=None
        for p in ap:
            if p[1]==POS0:
                qb=r.query_sequence[p[0]] if p[0] is not None else None
                bq=r.query_qualities[p[0]] if p[0] is not None else None
        if qb is None: continue
        left=min(p[1] for p in ap if p[1] is not None); right=max(p[1] for p in ap if p[1] is not None)
        end_dist=min(POS0-left, right-POS0)
        site.append(dict(read=r, base=qb.upper(), bq=bq, nm=r.get_tag("NM") if r.has_tag("NM") else None, end_dist=end_dist, start=r.reference_start+1))
    alt=[s for s in site if s["base"]==ALT]
    ref=[s for s in site if s["base"]==REF]
    d={"depth":len(site),"ref":len(ref),"alt":len(alt),"other":len(site)-len(ref)-len(alt)}
    d["ref_nm_median"]=statistics.median([s["nm"] for s in ref]) if ref else None
    d["ref_nm_values"]=sorted([s["nm"] for s in ref])
    d["ref_end_dist_median"]=statistics.median([s["end_dist"] for s in ref]) if ref else None
    d["ref_end_dist_within30"]=sum(1 for s in ref if s["end_dist"]<=30)
    d["ref_end_dist_within5"]=sum(1 for s in ref if s["end_dist"]<=5)
    d["ref_distinct_starts"]=len(set(s["start"] for s in ref))
    # alt read detail
    ad=[]
    for s in alt:
        r=s["read"]
        ad.append(dict(bq=s["bq"], nm=s["nm"], mq=r.mapping_quality, end_dist=s["end_dist"],
                       start=s["start"], strand="-" if r.is_reverse else "+",
                       read_len=r.query_length,
                       mism=[dict(pos=m[0], ref=m[1], read=m[2], bq=m[3]) for m in mismatches(r)]))
    d["alt_detail"]=ad
    # ref reads: count ref reads with end_dist<=30 for baseline of "near-end" rate
    out[name]=d
    bam.close()

print(json.dumps(out, indent=1))
