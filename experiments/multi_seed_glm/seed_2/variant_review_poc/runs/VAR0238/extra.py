import sys, json
import statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM="chr14"; POS1=94761506; POS0=POS1-1; REF="T"; ALT="C"

def nm_of(r):
    try: return int(r.get_tag("NM"))
    except KeyError: return None

out = {}

for tag, opener in [("tumor", open_tumor), ("normal", open_normal)]:
    bam = opener()
    # -- Ref-read NM baseline at the site --
    nms_ref=[]; nms_all={0:0,1:0,2:0,3:0,4:0}; gt5=0
    ref_bq=[]; other_bases={}
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail: continue
            if pr.query_position is None or a.query_sequence is None: continue
            b = a.query_sequence[pr.query_position].upper()
            nm = nm_of(a)
            if b == REF and nm is not None:
                nms_ref.append(nm)
                nms_all[min(nm,4)] = nms_all.get(min(nm,4),0)+1
                if nm>4: gt5+=1
                if a.query_qualities is not None: ref_bq.append(int(a.query_qualities[pr.query_position]))
            if b not in (REF,ALT): other_bases[b]=other_bases.get(b,0)+1
    out[tag+"_ref_nm"] = dict(n=len(nms_ref), mean=round(st.mean(nms_ref),3), median=st.median(nms_ref),
                              min=min(nms_ref), max=max(nms_ref), hist=nms_all)
    out[tag+"_ref_bq_lt20"] = sum(1 for q in ref_bq if q<20)
    out[tag+"_other_bases"] = other_bases

    # -- Neighborhood scan: for pos in [POS0-60, POS0+60], base composition of primary aligned reads
    scan={}
    for p in range(POS0-60, POS0+61):
        counts={REF:0}
        for col in bam.pileup(CHROM, p, p+1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=13, ignore_overlaps=False):
            if col.reference_pos != p: continue
            for pr in col.pileups:
                a=pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail: continue
                if pr.query_position is None or a.query_sequence is None: continue
                b=a.query_sequence[pr.query_position].upper()
                counts[b]=counts.get(b,0)+1
        total=sum(counts.values())
        nonref = total - counts.get(REF,0)
        scan[p+1] = dict(total=total, ref=counts.get(REF,0), nonref_gt13bq=nonref,
                         top_nonref=None if nonref==0 else max(((k,v) for k,v in counts.items() if k!=REF), key=lambda x:x[1]))
    # summarize: positions with nonref counts
    hotspots = {p:d for p,d in scan.items() if d["nonref_gt13bq"]>=8}
    out[tag+"_neighbor_scan_pos_range"] = f"{POS0-60+1}-{POS0+61}"
    out[tag+"_neighbor_hotspots_ge8_nonref"] = {str(p):d for p,d in hotspots.items()}
    max_nonref_pos = max(scan, key=lambda p: scan[p]["nonref_gt13bq"])
    out[tag+"_neighbor_max_nonref"] = dict(pos=max_nonref_pos, **scan[max_nonref_pos])
    bam.close()

print(json.dumps(out, indent=2))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0238/extra_features.json","w") as fh:
    json.dump(out, fh, indent=2)
