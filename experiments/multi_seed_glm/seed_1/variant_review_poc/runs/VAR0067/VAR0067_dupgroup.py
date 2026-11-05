#!/usr/bin/env python
"""Follow-up: examine the duplicate alt read's fragment clone group, and mate reads
of the alt-bearing fragments, around chr20:18276466 (G>C), VAR0067."""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr20", 18276465  # 0-based site
TARGET_NAMES = {
    "K00139:315:HKKFGBBXX:5:1201:19889:20936",
    "K00139:315:HKKFGBBXX:1:1104:11830:42700",
    "K00139:315:HKKFGBBXX:7:1112:20549:23134",
    "K00139:315:HKKFGBBXX:5:1222:28232:13482",
    "K00139:315:HKKFGBBXX:7:1213:17798:11900",  # dup, rev
}

def base_at(a, pos0):
    if not a.query_sequence or a.cigartuples is None:
        return None
    rp, qoff = a.reference_start, 0
    for op, ln in a.cigartuples:
        if op in (0, 7, 8):
            if rp <= pos0 < rp + ln:
                return a.query_sequence[qoff + pos0 - rp].upper()
            qoff += ln; rp += ln
        elif op == 1:
            qoff += ln
        elif op == 4:
            qoff += ln
        elif op in (2, 3):
            rp += ln
    return "DEL/SKIP"

def summarize(a):
    try: nm = int(a.get_tag("NM"))
    except KeyError: nm = None
    try: mq = int(a.get_tag("MQ"))
    except KeyError: mq = None
    return dict(name=a.query_name, flag=a.flag, unclipped_start=None,
                start=int(a.reference_start), end=(int(a.reference_end) if a.reference_end is not None else None),
                rev=bool(a.is_reverse), dup=bool(a.is_duplicate),
                sec=bool(a.is_secondary), supp=bool(a.is_supplementary),
                mapq=int(a.mapping_quality), nm=nm, mate_mq=mq,
                mate_start=int(a.next_reference_start) if a.next_reference_start >= 0 else None,
                mate_unmapped=bool(a.mate_is_unmapped), mate_rev=bool(a.mate_is_reverse),
                base_at_site=base_at(a, POS0), tlen=int(a.template_length),
                prox=a.get_tag("PG") if a.has_tag("PG") else None,
                # unclipped 5' coords for duplicate grouping
                uncl5=None, uncl3=None)

def unclipped_coords(a):
    # 5' unclipped position in reference orientation
    sc5 = 0
    if a.cigartuples:
        ops = a.cigartuples
        if a.is_reverse:
            sc5 = sum(l for op, l in ops if op == 4)  # leading softclip for rev read is at query end -> reference 3'
        else:
            sc5 = sum(l for op, l in ops if op == 4)
    left = int(a.reference_start)
    right = int(a.reference_end) if a.reference_end is not None else left
    if a.is_reverse:
        return right + sc5, left  # 5' = right end for reverse
    return left - sc5, right + sc5  # approx: 5' end, 3' end unclipped

tb = bam_access.open_tumor()
# wide fetch to catch mates and duplicate-group siblings
print("== Reads overlapping ~18276340-18276700 that are alt-bearing or mates of them ==")
for a in tb.fetch(CHROM, POS0 - 130, POS0 + 135):
    s = summarize(a)
    s["uncl5"], s["uncl3"] = unclipped_coords(a)
    if (s["base_at_site"] == "C") or (s["name"] in TARGET_NAMES):
        print(json.dumps(s))
print()
print("== All reads with unclipped 5' start in 18276440-18276455 window (dup-group neighborhood of 11900) ==")
cnt = 0
for a in tb.fetch(CHROM, POS0 - 130, POS0 + 135):
    u5, u3 = unclipped_coords(a)
    if 18276435 <= u5 <= 18276460:
        cnt += 1
        s = summarize(a)
        s["uncl5"], s["uncl3"] = u5, u3
        print(json.dumps(s))
print("count:", cnt)
print()
print("== Mates of the 4 primary alt reads (fetch by mate coords) ==")
mate_coords = {20936: 18276649, 42700: 18276850, 23134: 18276728, 13482: 18276684}
for nm_lbl, ms in mate_coords.items():
    print(f"-- mates near {ms} (for read name ...:{nm_lbl})")
    for a in tb.fetch(CHROM, ms - 5, ms + 5):
        s = summarize(a)
        print("  ", json.dumps(s))
tb.close()