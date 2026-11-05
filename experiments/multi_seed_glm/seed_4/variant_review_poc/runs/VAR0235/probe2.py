#!/usr/bin/env python
"""VAR0235 probe #2: characterise off-site mismatch@11468414, mates, and read 5."""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
import bam_access

CHROM = "chr12"; V = 11468314  # 0-based variant ref position (1-based 11468315)
W = 11468413  # 0-based for 1-based 11468414
R274 = 11468273  # 1-based 11468274 -> 0-based 11468273
R300 = 11468299  # 1-based 11468300 -> 0-based

def base_at(a, pos0):
    cols = a.get_reference_positions(full_length=False)
    if pos0 not in cols:
        return None
    q = cols.index(pos0)
    return a.query_sequence[q].upper()

def probe(sample, opener):
    bam = opener()
    at_v, at_w, mates = collections.Counter(), collections.Counter(), []
    for a in bam.fetch(CHROM, W, W + 1):  # reads overlapping 11468414 window
        for p, label in ((V, "v"), (W, "w")):
            pass
    # broader: one fetch over the pair region
    for a in bam.fetch(CHROM, 11468100, 11468600):
        if a.is_unmapped:
            continue
        b = base_at(a, V)
        c = base_at(a, W)
        if b is not None:
            at_v[b] += 1
        if c is not None:
            at_w[c] += 1
    # fetch mates explicitly: collect alt-read qnames
    alt_names, alt_mates = set(), []
    for a in bam.fetch(CHROM, V, V + 1):
        if a.is_unmapped:
            continue
        if base_at(a, V) == "T":
            alt_names.add(a.query_name)
    mate_detail = []
    for a in bam.fetch(CHROM, 11468100, 11468600):
        if a.query_name in alt_names and not base_at(a, V):
            mate_detail.append(dict(name=a.query_name, start=a.reference_start,
                                    rev=a.is_reverse, at_v=base_at(a, V), at_w=base_at(a, W),
                                    mq=int(a.mapping_quality), cig=a.cigarstring,
                                    nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None)))
    return dict(base_at_variant=dict(at_v), base_at_11468414=dict(at_w), mate_reads=mate_detail)

out = {s: probe(s, o) for s, o in (("tumor", bam_access.open_tumor),
                                   ("normal", bam_access.open_normal))}

# read 5 detail
bam = bam_access.open_tumor()
for a in bam.fetch(CHROM, V, V + 1):
    if a.query_name.startswith("K00139:315:HKKFGBBXX:1:2214:11830:44142"):
        out["read5"] = dict(name=a.query_name, flag=a.flag, cig=a.cigarstring,
                            ref_start=int(a.reference_start),
                            is_proper=a.is_proper_pair, is_dup=a.is_duplicate,
                            is_secondary=a.is_secondary, is_supp=a.is_supplementary,
                            at_v=base_at(a, V))
print(json.dumps(out, indent=1, default=str))