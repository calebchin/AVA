#!/usr/bin/env python
"""MD-tag mismatch inspection of the 6 alt reads, plus the 17845749 C>A reads."""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM = "chr1"
ALT_QNAMES = [
    "K00139:315:HKKFGBBXX:5:1225:17392:5817",
    "K00139:315:HKKFGBBXX:5:1218:23888:8313",
    "K00139:315:HKKFGBBXX:3:2121:10541:17578",
    "K00139:315:HKKFGBBXX:1:1217:14215:26157",
    "K00139:315:HKKFGBBXX:3:2201:21553:5606",
    "K00139:315:HKKFGBBXX:5:1225:21462:24048",
]
out = {}

def walk(bam, tag):
    hits = {}
    site_reads = {}   # qname -> (start,end) for reads covering 17845749 +/- read span
    for a in bam.fetch(CHROM, 17845600, 17845900):
        if (a.query_name in ALT_QNAMES or a.reference_start is not None) and a.query_sequence is not None:
            if a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            md = None
            try:
                md = a.get_tag("MD")
            except KeyError:
                pass
            if a.query_name in ALT_QNAMES:
                hits.setdefault(a.query_name, []).append(
                    dict(start=int(a.reference_start), end=int(a.reference_end),
                         rev=bool(a.is_reverse), md=md, cigar=str(a.cigartuples)))
            # reads covering 17845749 (pos0 17845748) that show C>A: check via md
    out[tag] = hits

t = bam_access.open_tumor()
walk(t, "tumor")
t.close()
n = bam_access.open_normal()
walk(n, "normal")
n.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_ext4.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))