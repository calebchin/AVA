import sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CH, POS, REF, ALT = "chr18", 44569722, "G", "T"
POS0 = POS - 1
WINDOW = 50  # +/- bp around pos

def scan(bam, name):
    out = {"name": name}
    reads = []
    for col in bam.pileup(CH, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail: continue
            qp = pr.query_position
            if qp is None: continue
            base = a.query_sequence[qp].upper()
            bq = int(a.query_qualities[qp]) if a.query_qualities is not None else None
            nm = int(a.get_tag("NM")) if a.has_tag("NM") else None
            reads.append(dict(base=base, bq=bq, mapq=int(a.mapping_quality),
                              rev=a.is_reverse, nm=nm, start=int(a.reference_start),
                              qpos=qp, qlen=a.query_length or len(a.query_sequence),
                              cigar=a.cigarstring, name=(a.query_name or "")[:12],
                              seq=a.query_sequence, qstart=a.query_alignment_start))
    ref = [r for r in reads if r["base"] == REF]
    alt = [r for r in reads if r["base"] == ALT]
    nm_ref = [r["nm"] for r in ref if r["nm"] is not None]
    out["depth_primary"] = len(reads)
    out["nm_ref"] = dict(n=len(nm_ref), mean=round(float(st.mean(nm_ref)),2) if nm_ref else None,
                         median=st.median(nm_ref) if nm_ref else None, max=max(nm_ref) if nm_ref else None)
    out["nm_alt"] = [r["nm"] for r in alt]
    # alt read detail + local read context around the variant position
    detail = []
    for r in alt:
        i = r["qpos"]
        lo, hi = max(0, i-10), min(r["qlen"], i+11)
        detail.append(dict(read=r["name"], strand="-" if r["rev"] else "+", bq=r["bq"], mapq=r["mapq"],
                           nm=r["nm"], start=r["start"], qpos=i, end_d=min(i, r["qlen"]-1-i),
                           cigar=r["cigar"], local=" ".join(r["seq"][lo:i])+" ["+r["seq"][i]+"] "+" ".join(r["seq"][i+1:hi])))
    out["alt_detail"] = detail
    # context ref bases around locus
    it = bam.pileup(CH, POS0-5, POS0+6, truncate=False, stepper="nofilter", max_depth=200,
                    min_base_quality=0)
    out["strand_fwd_frac_alt"] = (sum(1 for r in alt if not r["rev"])/len(alt)) if alt else None
    return out

res = [scan(bam_access.open_tumor(), "tumor"), scan(bam_access.open_normal(), "normal")]
print(json.dumps(res, indent=1))
