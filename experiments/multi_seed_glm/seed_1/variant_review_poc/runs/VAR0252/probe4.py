#!/usr/bin/env python
"""Probe 4: alignment ambiguity evidence for the 4 tumor alt reads (AS/XS/NH tags,
mate positions), the same for ref reads as baseline, plus normal counts at
67282065/70/104."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

ALT_NAMES = ["K00139:315:HKKFGBBXX:3:2224:26740:23696",
             "K00139:315:HKKFGBBXX:5:1207:14601:44335",
             "K00139:315:HKKFGBBXX:7:2106:29003:7856",
             "K00139:315:HKKFGBBXX:1:1220:27481:19213"]

def tag(aln, t):
    try:
        return aln.get_tag(t)
    except KeyError:
        return None

print("== TUMOR alt reads: cigars/tags/mates ==")
bam = bam_access.open_tumor()
for col in bam.pileup("chr5", 67282063, 67282064, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != 67282063:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if pr.query_position is None or a.query_sequence is None:
            continue
        if a.query_sequence[pr.query_position].upper() != "T":
            continue
        if a.is_duplicate or a.is_secondary or a.is_supplementary:
            continue
        print(a.query_name)
        print("   cigar", a.cigarstring, "mapq", a.mapping_quality, len(a.query_sequence), "bp",
              "NM", tag(a, "NM"), "AS", tag(a, "AS"), "XS", tag(a, "XS"), "NH", tag(a, "NH"),
              "mate_rstart", a.next_reference_start, "mate_chr", a.next_reference_id,
              "flag_rev", a.is_reverse, "mate_rev", a.mate_is_reverse,
              "ins_size", a.template_length)

print("\n== TUMOR ref reads (first 10): baseline tags ==")
n = 0
for col in bam.pileup("chr5", 67282063, 67282064, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != 67282063:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if pr.query_position is None or a.query_sequence is None:
            continue
        if a.query_sequence[pr.query_position].upper() != "C":
            continue
        if a.is_duplicate or a.is_secondary or a.is_supplementary:
            continue
        if n >= 10:
            break
        n += 1
        print(a.query_name[-14:], "cigar", a.cigarstring[:30], "mapq", a.mapping_quality,
              len(a.query_sequence), "bp", "NM", tag(a, "NM"), "AS", tag(a, "AS"),
              "XS", tag(a, "XS"), "NH", tag(a, "NH"), "mate_rstart", a.next_reference_start,
              "ins", a.template_length, "rev", a.is_reverse)
    if n >= 10:
        break

print("\n== NORMAL pileup at 67282065/70/104 ==")
bn = bam_access.open_normal()
for p in (67282065, 67282070, 67282104):
    cnt = collections.Counter()
    nonc = []
    for col in bn.pileup("chr5", p - 1, p, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p - 1:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if pr.query_position is None or a.query_sequence is None:
                continue
            b = a.query_sequence[pr.query_position].upper()
            bq = int(a.query_qualities[pr.query_position]) if a.query_qualities else -1
            cnt[b] += 1
            if b != "C":
                nonc.append(f"{b}/bq{bq}/{'R' if a.is_reverse else 'F'}/{a.query_name[-14:]}")
        break
    print(f"  {p}: {dict(cnt)} nonC: {nonc}")
bn.close()