import sys, os, json, statistics as st
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS1, REF, ALT = "chr7", 226013, "T", "C"
POS0 = POS1 - 1

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            rec = dict(mapq=int(a.mapping_quality), is_rev=bool(a.is_reverse),
                       ref_start=int(a.reference_start), cigar=a.cigarstring,
                       nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                       tlen=int(a.template_length or 0),
                       mate_mapq=None)
            if qpos is not None and a.query_sequence is not None:
                rec["base"] = a.query_sequence[qpos].upper()
                rec["bq"] = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
                rec["qpos"] = int(qpos)
                rec["qlen"] = a.query_length or len(a.query_sequence)
                rec["end_dist"] = min(qpos, rec["qlen"]-1-qpos)
                # window +-15bp ref coords around site: gather aligned query bases
                seq = a.query_sequence
                quals = a.query_qualities
                wpairs = a.get_aligned_pairs()
                wstart, wend = POS0-15, POS0+16
                mm = 0; indel = 0; lowq = 0
                # count mismatches to reference in window using ref from read's own context? use NM overall + local CIGAR indels
                for op,l in (a.cigartuples or []):
                    if op in (1,2,3): indel += l
                rec["indel_tot"] = indel
            else:
                rec["base"] = None; rec["bq"] = None; rec["qpos"] = None; rec["qlen"]=None
                rec["end_dist"] = None; rec["indel_tot"] = None
            rec["dup"] = bool(a.is_duplicate); rec["sec"]=bool(a.is_secondary); rec["supp"]=bool(a.is_supplementary)
            out.append(rec)
    return out

def summarize(name):
    bam = open_tumor() if name=="tumor" else open_normal()
    recs = collect(bam)
    prim = [r for r in recs if not (r["dup"] or r["sec"] or r["supp"]) and r.get("base")=="C" or (r.get("base")==REF)]
    alt=[r for r in recs if r.get("base")==ALT and not (r["dup"] or r["sec"] or r["supp"])]
    ref=[r for r in recs if r.get("base")==REF and not (r["dup"] or r["sec"] or r["supp"])]
    info={}
    info["depth_primary"]=len(prim)
    info["alt_n"]=len(alt); info["ref_n"]=len(ref)
    nmref=[r["nm"] for r in ref if r["nm"] is not None]
    nmlt=[r["nm"] for r in alt if r["nm"] is not None]
    info["ref_nm"]=dict(n=len(nmref),mean=round(float(st.mean(nmref)),2),median=st.median(nmref),p90=sorted(nmref)[int(0.9*len(nmref))-1])
    info["alt_nm"]=dict(n=len(nmlt),mean=round(float(st.mean(nmlt)),2),median=st.median(nmlt))
    info["alt_qpos"]=sorted([r.get("qpos") for r in alt])
    info["alt_qlen"]=sorted([r.get("qlen") for r in alt])
    info["alt_frac_of_read"]=sorted([round(r["qpos"]/r["qlen"],3) for r in alt if r["qlen"]])
    info["alt_ref_starts"]=sorted([r["ref_start"] for r in alt])
    info["ref_ref_starts_distinct"]=len(set([r["ref_start"] for r in ref]))
    info["alt_indel_tot"]=[r["indel_tot"] for r in alt]
    info["ref_indel_frac"]=round(sum(1 for r in ref if r["indel_tot"])/len(ref),3) if ref else None
    info["ref_lowMQ_frac"] = round(sum(1 for r in ref if r["mapq"]<20)/len(ref),3) if ref else None
    info["alt_lowMQ_frac"] = round(sum(1 for r in alt if r["mapq"]<20)/len(alt),3) if alt else None
    # fragment starts shared between alt reads
    from collections import Counter
    info["alt_start_counts"]={str(k):v for k,v in Counter([r["ref_start"] for r in alt]).items()}
    # same-orientation fragment-pair check: F1R2 style, alt fragment start pairs
    bam.close()
    return info

res={"tumor":summarize("tumor"),"normal":summarize("normal")}
with open("extra_features.json","w") as f: json.dump(res,f,indent=1)
print(json.dumps(res,indent=1))
