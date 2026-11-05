#!/usr/bin/env python
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    for target in (10259681, 10259769):
        pos0 = target - 1
        for col in bam.pileup("chr12", pos0, pos0 + 1, truncate=True, stepper="nofilter",
                              max_depth=50, min_base_quality=0):
            if col.reference_pos != pos0:
                continue
            shown = 0
            for pr in col.pileups:
                a = pr.alignment
                q = pr.query_position
                if a.is_secondary or a.is_supplementary or a.is_duplicate:
                    continue
                md = a.get_tag("MD") if a.has_tag("MD") else None
                refseq = a.get_reference_sequence() if a.has_tag("MD") else None
                print(label, "site", target, "read", a.query_name[:20], "start", a.reference_start + 1,
                      "rev", a.is_reverse, "qbase", a.query_sequence[q].upper(), "MD", md)
                if refseq is not None and q is not None and (q - a.reference_start) < len(refseq):
                    print("   idxcheck: mdref_base_at_qp_rel", refseq[q].upper(), "  (qpos rel to refspan not direct; showing refspan head/tail)")
                    print("   refspan head:", refseq[:15], "... tail:", refseq[-15:])
                pairs = [p for p in a.get_aligned_pairs(matches_only=True) if abs((p[1] + 1) - target) <= 1]
                for qq, rr in pairs:
                    print("   gp", rr + 1, "querybase", a.query_sequence[qq].upper(),
                          "refspan_char", refseq and (refseq[rr - a.reference_start].upper() if (rr - a.reference_start) < len(refseq) else None),
                          "bq", a.query_qualities[qq])
                shown += 1
                if shown >= 2:
                    break
    bam.close()