import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
CHROM, POS = "chr19", 32282318  # 0-based offset POS-1

def per_read_alt_support(fh, want=("A",)):
    rows=[]
    for p in fh.pileup(CHROM, POS-1, POS, stepper="all", min_base_quality=0, min_mapping_quality=0):
        if p.reference_pos != POS-1: continue
        for r in p.pileups:
            a=r.alignment
            if r.is_del or r.is_refskip or not a.query_sequence: continue
            b=a.query_sequence[r.query_position]
            bq=a.query_qualities[r.query_position] if a.query_qualities is not None else None
            pos_in_read=r.query_position
            rows.append(dict(read=a.query_name, base=b, bq=bq, mq=a.mapping_quality,
                             strand="+" if a.is_forward else "-",
                             start=a.reference_start, end_dist_from_left=pos_in_read,
                             end_dist_from_right=len(a.query_sequence)-pos_in_read-1,
                             nm=a.get_tag("NM") if a.has_tag("NM") else None,
                             flag=a.flag, dup=a.is_duplicate))
        break
    return rows

out={"__changed__":"pos_in_read added; also window-mismatch context scan"}
for name,op in (("tumor",open_tumor),("normal",open_normal)):
    fh=op()
    alts=[r for r in per_read_alt_support(fh) if r["base"]=="A"]
    out[name]={"alt_reads":alts,"n_alt":len(alts)}
    fh.close()

json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0293/extra_features.json","w"), indent=1)
print("n alt reads reconstructed:", {k:v["n_alt"] for k,v in out.items() if isinstance(v,dict)})
for r in out["tumor"]["alt_reads"]:
    print(r["read"], r["strand"], "bq",r["bq"],"mq",r["mq"],"distL",r["end_dist_from_left"],"distR",r["end_dist_from_right"],"NM",r["nm"],"dup",r["dup"])
