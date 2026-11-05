#!/usr/bin/env python
"""VAR0228 supplemental 5: coordinate/convention verification.
For tumor: for reads covering 1-based 17037894..17037900 print raw aligned bases;
print MD/NM for our alt reads; print pileup per-column consensus 17037890..17037900;
check a forward read's with_seq vs MD. Establishes exact hotspot column and pysam
conventions. Uses only the two alignment files via bam_access. No verdict emitted.
"""
import argparse, json, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

LO1, HI1 = 17037890, 17037900
out = {"range": [LO1, HI1]}
bam = bam_access.open_tumor()

# A) pileup per-column detail over 17037890..17037900
cols = {}
for col in bam.pileup("chr22", LO1 - 1, HI1, truncate=False, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    counts = {}
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        q = pr.query_position
        if q is None or aln.query_sequence is None:
            continue
        b = aln.query_sequence[q].upper()
        counts[b] = counts.get(b, 0) + 1
    cols[col.reference_pos + 1] = counts
print("A) pileup counts per 1-based column:", json.dumps({k: cols[k] for k in sorted(cols)}, default=str))

# B) our alt reads: raw bases around 17037890-17037900 and their mapped ref positions
names = ["K00139:315:HKKFGBBXX:3:1128:8785:15662",
         "K00139:315:HKKFGBBXX:3:2120:12053:3180",
         "K00139:315:HKKFGBBXX:3:2121:12215:21639"]
for aln in bam.fetch("chr22", LO1 - 1, HI1):
    if aln.query_name not in names:
        continue
    d = dict(qname=aln.query_name, start0=aln.reference_start, rev=aln.is_reverse,
             cigar=str(aln.cigarstring), NM=aln.get_tag("NM") if aln.has_tag("NM") else None,
             MD=aln.get_tag("MD") if aln.has_tag("MD") else None)
    seq = aln.query_sequence
    pairs = [(q, r, s) for q, r, s in aln.get_aligned_pairs(with_seq=True)]
    seg = []
    for q, r, s in pairs:
        if q is None or r is None:
            continue
        if LO1 - 1 <= r <= HI1 - 1 or r in (17037972, 17037896, 17037897):
            seg.append(dict(qpos=q, ref1=r + 1, read_base=seq[q].upper() if seq else None,
                            ref_with_seq=(s.upper() if s else None)))
    d["bases_in_window"] = seg
    out["alt_read_check"] = out.get("alt_read_check", []) + [d]

# C) a forward read covering the hotspot: compare with_seq vs raw base and MD
for aln in bam.fetch("chr22", LO1 - 1, HI1):
    if aln.is_reverse or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
        continue
    if aln.query_name in names:
        continue
    seq = aln.query_sequence
    if not seq or not aln.has_tag("MD"):
        continue
    pairs = [(q, r, s) for q, r, s in aln.get_aligned_pairs(with_seq=True)]
    mism_from_md = []
    # parse MD
    import re
    md = aln.get_tag("MD")
    pos = aln.reference_start
    for tok in re.findall(r"\d+|[ACGTN]|\^[A-Z]+", md):
        if tok.isdigit():
            pos += int(tok)
        elif tok.startswith("^"):
            pos += len(tok) - 1
        else:
            mism_from_md.append((pos, tok))
    seg = []
    for q, r, s in pairs:
        if q is None or r is None:
            continue
        if LO1 - 1 <= r <= HI1 - 1:
            seg.append(dict(qpos=q, ref1=r + 1, read_base=seq[q].upper(),
                            with_seq=(s.upper() if s else None)))
    d = dict(qname=aln.query_name, rev=False, MD=md,
             md_sub_positions_1based=[p + 1 for p, _ in mism_from_md],
             bases_in_window=seg,
             raw_base_at_first_md_sub=None)
    for q, r, s in pairs:
        if r is not None and (r + 1) in [p + 1 for p, _ in mism_from_md]:
            d["raw_base_at_first_md_sub"] = seq[q].upper() if seq else None
            d["with_seq_at_md_sub"] = s.upper() if s else None
            break
    out.setdefault("forward_read_convention_check", []).append(d)

bam.close()
with open("supp_verify.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))