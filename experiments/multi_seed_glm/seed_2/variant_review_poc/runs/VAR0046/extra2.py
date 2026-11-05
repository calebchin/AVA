import sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
CHROM, POS0, POS1 = "chr7", 42794969, 42794970
out = {}
for name, h in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    ref_nm, nms_all = [], []
    for col in h.pileup(CHROM, POS0, POS1, truncate=True, stepper="nofilter",
                        max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            try: nm = int(aln.get_tag("NM"))
            except KeyError: continue
            nms_all.append(nm)
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if qpos is not None else None
            if base != "C": ref_nm.append(nm)
    out[name] = dict(n=len(nms_all),
                     nm_hist=dict((v, nms_all.count(v)) for v in sorted(set(nms_all))),
                     ref_nm_hist=dict((v, ref_nm.count(v)) for v in sorted(set(ref_nm))),
                     ref_nm_median=st.median(ref_nm) if ref_nm else None)
print(json.dumps(out, indent=1))
