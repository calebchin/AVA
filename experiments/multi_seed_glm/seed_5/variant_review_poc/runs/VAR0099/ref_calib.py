#!/usr/bin/env python
# CALIBRATION: ref-read end_dist distribution + strand x base matrix at the site (tumor+normal).
import sys, statistics as st, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
CHROM, POS0 = "chr14", 25862917-1
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        ed_ref, mat = [], collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary: continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None: continue
            b = a.query_sequence[qp].upper()
            ed = min(qp, len(a.query_sequence)-1-qp)
            mat[(("+" if not a.is_reverse else "-"), b)] += 1
            if b != "A":
                ed_ref.append(ed)
        ed_ref.sort()
        print("==", name, "strand x base:", dict(mat))
        if ed_ref:
            print("   ref end_dist: n=%d min=%s p25=%s median=%s p75=%s max=%s  frac<=5:%.3f frac<=30:%.3f" % (
                len(ed_ref), ed_ref[0], ed_ref[len(ed_ref)//4], st.median(ed_ref), ed_ref[3*len(ed_ref)//4], ed_ref[-1],
                sum(1 for x in ed_ref if x<=5)/len(ed_ref), sum(1 for x in ed_ref if x<=30)/len(ed_ref)))