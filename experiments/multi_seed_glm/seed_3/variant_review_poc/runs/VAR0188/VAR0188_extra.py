import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, POS0 = "chr19", 21756072, 21756071  # 1-based -> 0-based
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0188/extra_features.json"

res = {}
seq = {}
for name, openf in (("tumor", open_tumor), ("normal", open_normal)):
    f = openf()
    nms_ref, nms_alt, other = [], [], {}
    for r in f.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        # find query position for POS
        qpos = None
        for qp, rp in r.get_aligned_pairs():
            if rp == POS0 and qp is not None:
                qpos = qp
                break
        if qpos is None:
            continue
        base = r.query_sequence[qpos] if r.query_sequence else None
        if base is None:
            continue
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if name == "tumor" and r.query_sequence:
            seq.setdefault(base, []).append(qpos)
        if base == "G":
            nms_ref.append(nm)
        elif base == "A":
            nms_alt.append(nm)
        else:
            other[base] = other.get(base, 0) + 1
    nms_ref = [x for x in nms_ref if x is not None]
    nms_alt = [x for x in nms_alt if x is not None]
    res[name] = {
        "ref_nm_median": statistics.median(nms_ref) if nms_ref else None,
        "ref_nm_mean": round(statistics.mean(nms_ref), 2) if nms_ref else None,
        "ref_nm_gt1": sum(1 for x in nms_ref if x > 1),
        "ref_n": len(nms_ref),
        "alt_nm_median": statistics.median(nms_alt) if nms_alt else None,
        "alt_nm_mean": round(statistics.mean(nms_alt), 2) if nms_alt else None,
        "alt_obs": len(nms_alt),
        "other_bases": other,
    }
    f.close()

# reference sequence context around the site
f = open_tumor()
try:
    seq_obj = f.get_reference_sequence() if hasattr(f, "get_reference_sequence") else None
except Exception:
    seq_obj = None
# use fasta via header? try fetch of reference from an alignment file often not available; use first approach:
f.close()

# context from read consensus is not needed; instead check local surroundings via reads spanning +/-20bp
f = open_tumor()
span_reads = [r for r in f.fetch(CHROM, POS0 - 25, POS0 + 25) if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
f.close()
res["reads_spanning_50bp_window"] = len(span_reads)

with open(OUT, "w") as fh:
    json.dump(res, fh, indent=2)
print(json.dumps(res, indent=2))