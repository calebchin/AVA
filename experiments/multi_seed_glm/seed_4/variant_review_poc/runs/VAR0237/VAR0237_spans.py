#!/usr/bin/env python
"""Check spans: do reads carrying the divergent-haplotype bases at 29359346 (A)
also cover 29359345, and with which base? For tumor and normal. Also list alt
fragment spans for the 6 tumor G>T reads and their mates' alignment block coords.
"""
import sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

bt = bam_access.open_tumor()
bn = bam_access.open_normal()


def span_check(bam, tag):
    # collect reads covering 29359345 with their base there
    for label, (p0, querybase) in {"A@29359346": (29359345, "A"),
                                   "T@29359263": (29359262, "T"),
                                   "A@29359310": (29359309, "A")}.items():
        carry = set()
        for col in bam.pileup("chr20", p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0):
            if col.reference_pos != p0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate:
                    continue
                if pr.query_position is not None and a.query_sequence and \
                        a.query_sequence[pr.query_position].upper() == querybase:
                    carry.add(a.query_name)
        # for each such read (primary, the 29359345-spanning alignment), report base at 29359345
        out = []
        for a in bam.fetch("chr20", 29359344, 29359346):
            if a.query_name in carry and not (a.is_secondary or a.is_supplementary):
                bp = None
                for qpos, rpos in a.get_aligned_pairs(matches_only=True):
                    if rpos == 29359344:
                        bp = a.query_sequence[qpos].upper()
                if bp is None:
                    continue
                try: nm = int(a.get_tag("NM"))
                except KeyError: nm = None
                out.append(f"{a.qname[-12:]}:{bp if bp else 'del'}(mq{a.mapping_quality},nm{nm},"
                           f"span {a.reference_start+1}-{a.reference_end})")
        print(f"{tag} {label} carriers covering 29359345: {out}")


span_check(bt, "TUMOR")
print()
span_check(bn, "NORMAL")