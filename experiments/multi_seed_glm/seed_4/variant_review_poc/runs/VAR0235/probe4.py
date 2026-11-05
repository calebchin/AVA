#!/usr/bin/env python
"""VAR0235 probe #4: test whether MD tags are consistent with NM tags (stale MD?),
and summarize read bases at 0-based 11468414, 11468600, 11468780 vs MD ref char.
"""
import json, sys, collections, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM = "chr12"

def clean_positions(a):
    md = a.get_tag("MD") if a.has_tag("MD") else None
    if md is None:
        return {}
    pos = a.reference_start
    mism = {}
    for tok in re.findall(r"[0-9]+|[ACGTNacgtn]+|\^[ACGTNacgtn]+", md):
        if tok[0].isdigit():
            pos += int(tok)
        elif tok[0] == "^":
            pos += len(tok) - 1
        else:
            for ch in tok:
                mism[pos] = ch
                pos += 1
    return mism

SITES = [11468414, 11468600, 11468780]  # 0-based candidates

def probe(sample, opener):
    bam = opener()
    summary = {s: collections.Counter() for s in SITES}
    nm0_spanning = []
    for a in bam.fetch(CHROM, 11468000, 11469000):
        if a.is_unmapped or a.cigartuples is None:
            continue
        try:
            nm = int(a.get_tag("NM"))
        except KeyError:
            nm = None
        mism = clean_positions(a)
        for s in SITES:
            if a.reference_start <= s < (a.reference_end or a.reference_start):
                refc = mism.get(s)
                cols = a.get_reference_positions(full_length=False)
                rb = a.query_sequence[cols.index(s)].upper() if s in cols else None
                summary[s][f"ref{refc}/read{rb}"] += 1
        if s_ok(a, SITES) and nm == 0:
            nm0_spanning.append(dict(name=a.query_name, start=a.reference_start, end=a.reference_end, md=a.get_tag("MD")))
    return {str(s): dict(summary[s]) for s in SITES} | {"nm0_spanning_count": len(nm0_spanning),
                                                        "nm0_spanning_examples": nm0_spanning[:3]}

def s_ok(a, sites):
    return any(a.reference_start <= s < (a.reference_end or 0) for s in sites)

print(json.dumps({s: probe(s, o) for s, o in (("tumor", bam_access.open_tumor),
                                              ("normal", bam_access.open_normal))}, indent=1, default=str))