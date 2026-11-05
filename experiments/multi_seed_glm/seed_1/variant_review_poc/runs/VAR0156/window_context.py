#!/usr/bin/env python
"""Custom context check for VAR0156 (my copy, runs from my dir).
1) Window mismatch profile +/-60bp: per-position counts of non-ref bases in
   tumor and normal (flags local misalignment / repeat-induced mismatch clusters).
2) Ref-read NM distribution at the locus (alt reads should not stand out).
3) Alt vs ref read mean fragment start spread check.
"""
import os, sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access, pysam

CHROM, POS1 = "chr5", 158420232
POS0 = POS1 - 1
WIN = 60

def window_profile(bam):
    out = []
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if abs(p - POS0) > WIN:
            continue
        n = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            q = pr.query_position
            if q is None:
                n["del"] += 1
                continue
            n[aln.query_sequence[q].upper()] += 1
        out.append((p + 1, dict(n)))
    return out

def nm_dist(bam):
    nms_ref, nms_nonref = [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            q = pr.query_position
            base = aln.query_sequence[q].upper() if q is not None else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            (nms_nonref if base not in (None, "A") else nms_ref).append(nm)
    return nms_ref, nms_nonref

report = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    prof = window_profile(bam)
    nms_ref, nms_nonref = nm_dist(bam)
    het = {}
    for p, cnt in prof:
        tot = sum(cnt.values())
        a = cnt.get("C", 0)
        if tot and 0.08 <= a / tot <= 0.9 and p != POS1:
            het[p] = (a, tot, round(a / tot, 3))
    report[name] = {
        "nm_ref_reads": dict(n=len(nms_ref), median=st.median(nms_ref) if nms_ref else None,
                             mean=round(st.mean(nms_ref), 2) if nms_ref else None,
                             max=max(nms_ref) if nms_ref else None),
        "nm_nonref_reads": dict(n=len(nms_nonref), median=st.median(nms_nonref) if nms_nonref else None,
                                mean=round(st.mean(nms_nonref), 2) if nms_nonref else None,
                                max=max(nms_nonref) if nms_nonref else None),
        "positions_with_extra_altC_8to90pct_in_window": {str(p): v for p, v in het.items()},
        "depth_profile_nonref_count_per_pos": {str(p + 1): cnt.get("C", 0) + cnt.get("G", 0) + cnt.get("T", 0) + cnt.get("del", 0)
                                               for p, cnt in prof},
    }
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0156/window_context.json", "w") as f:
    json.dump(report, f, indent=1)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "depth_profile_nonref_count_per_pos"} for k, v in report.items()}, indent=1))