#!/usr/bin/env python
"""Follow-up: characterize the minor-T cluster adjacent to VAR0288 and alt-read error context."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POS0 = 7329171  # variant, 0-based
MINOR_POS0S = [7329173, 7329174, 7329176]  # 7329174,7329175,7329177 1-based

bam = bam_access.open_tumor()

def reads_at(p0):
    out = []
    for a in bam.fetch("chr2", p0, p0 + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.reference_start > p0 or a.reference_end is None or a.reference_end <= p0:
            continue
        for q, r in a.get_aligned_pairs(matches_only=True):
            if r == p0:
                if a.query_sequence:
                    out.append((a.query_name, a.query_sequence[q].upper(),
                                int(a.query_qualities[q]) if a.query_qualities else None,
                                ("-" if a.is_reverse else "+"), int(a.reference_start),
                                a.query_length, int(a.get_tag("NM")) if a.has_tag("NM") else None))
                break
    return out

print("== adjacent-position minor reads (tumor) ==")
byname = collections.defaultdict(set)
for p0 in MINOR_POS0S:
    rs = reads_at(p0)
    cov = collections.Counter(x[1] for x in rs)
    print(f"pos {p0+1}: {dict(cov)}")
    for name, base, bq, strand, start, rlen, nm in rs:
        if base != "A":  # top per window output; print everything non-major as reported
            pass
    # print the non-major reads (major from window scan: 74=A,75=C,77=G)
    major = {"7329174": "A", "7329175": "C", "7329177": "G"}[str(p0 + 1)]
    for name, base, bq, strand, start, rlen, nm in rs:
        if base != major:
            byname[name].add(p0 + 1)
            print(f"   minor {base} BQ={bq} strand={strand} start={start} len={rlen} NM={nm} name={name}")

print("== read names supporting minor T at multiple adjacent positions ==")
for name, poss in byname.items():
    if len(poss) > 1:
        print("  ", name, sorted(poss))

print("== alt-read-adjacent context: do alt reads also carry the adjacent minor Ts? ==")
alt_names = {"K00139:315:HKKFGBBXX:1:2118:18265:4621", "K00139:315:HKKFGBBXX:5:1122:11454:21692",
             "K00139:315:HKKFGBBXX:5:1227:25867:20250", "K00139:315:HKKFGBBXX:7:2227:19838:25806"}
for name in sorted(alt_names):
    if name in byname:
        print("  ", name, "also minor at", sorted(byname[name]))

# sequence context: count the reference base after the variant position from depth-10 reads
print("== context bases at variant+1 and variant-1 (from consensus) ==")
for off in (-1, 1):
    p0 = POS0 + off
    cov = collections.Counter(x[1] for x in reads_at(p0))
    print(f"  pos {p0+1}: {dict(cov)}")

# NM distribution of ref reads (error baseline)
nms_ref = [int(a.get_tag("NM")) for a in bam.fetch("chr2", POS0, POS0 + 1)
           if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail) and a.has_tag("NM")]
print("== NM tag distribution (all reads spanning variant, tumor) ==")
print(dict(sorted(collections.Counter(nms_ref).items())))
bam.close()