import sys, json
from collections import Counter

import pysam

WROOT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc"
sys.path.insert(0, WROOT + "/scripts")
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = "chr9", 2503017, "C", "T"
out = {"tumor": {}, "normal": {}}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    win = 20  # context +-20bp
    ref_nms = []
    ref_bqs = []
    alt_by_bq = []
    ctx_alts = Counter()  # alt base in reads at neighboring positions (error context)
    pos_alts = {}
    for r in bam.fetch(chrom, pos - 1 - 30, pos - 1 + 30):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.mapping_quality < 1:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        refpos = r.get_reference_positions()
        # find exact index of the locus
        idx = None
        for i, p in enumerate(refpos):
            if p == pos - 1:
                idx = i
                break
        if idx is None:
            continue
        if not (r.query_length and 0 <= idx < r.query_length):
            continue
        base = seq[idx].upper()
        bq = int(qual[idx])
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if base == ref:
            ref_nms.append(nm)
            ref_bqs.append(bq)
            # neighbor bases in this ref read
            for d in range(-5, 6):
                j = idx + d
                if 0 <= j < r.query_length and refpos[j] == refpos[idx] + d:
                    b = seq[j].upper()
                    if b != ref and d != 0 and qual[j] >= 20:
                        pass  # not needed
        elif base == alt:
            alt_by_bq.append(bq)
        # also count near-locus mismatches in all reads (error clustering)
        for d in range(-3, 4):
            j = idx + d
            if 0 <= j < r.query_length:
                p = refpos[j]
                if p is not None:
                    b = seq[j].upper()
                    exp = ref if d == 0 else None
                    if b != exp:
                        key = (pos + d, b)
                        pos_alts.setdefault(key, set()).add(r.query_name)
    def stat(v):
        v = sorted([x for x in v if x is not None])
        if not v:
            return None
        n = len(v)
        return {"n": n, "mean": sum(v) / n, "median": v[n // 2], "min": v[0], "max": v[-1]}
    out[name]["ref_nm"] = stat(ref_nms)
    out[name]["ref_bq_min20_count"] = sum(1 for b in ref_bqs if b < 20)
    out[name]["lowbq_mismatch_positions"] = {
        f"{p}:{b}": len(s) for (p, b), s in sorted(pos_alts.items()) if len(s) >= 2
    }
    out[name]["all_mismatch_positions_near"] = {
        f"{p}:{b}": len(s) for (p, b), s in sorted(pos_alts.items())
    }
    bam.close()

print(json.dumps(out, indent=1, default=str))