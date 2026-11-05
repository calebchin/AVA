#!/usr/bin/env python
"""VAR0020 follow-ups: (1) is chr17:79215399 C restricted to alt reads?
(2) are the 11 alt reads mate pairs of fewer fragments?"""
import os, sys
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0020")
import bam_access  # noqa: E402

CHROM, POS1 = "chr17", 79215474
POS0 = POS1 - 1
TGT = 79215399

bam = bam_access.open_tumor()

# read names supporting alt at locus
alt_names, ref_names = set(), set()
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pu in col.pileups:
        aln = pu.alignment
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        if pu.is_del or pu.is_refskip or pu.query_position is None or not aln.query_sequence:
            continue
        if aln.query_sequence[pu.query_position] == "A":
            alt_names.add((aln.query_name, aln.is_reverse))
        else:
            ref_names.add((aln.query_name, aln.is_reverse))

# pileup at 79215399 with base per read
print("Pileup chr17:79215399 (tumor):")
for col in bam.pileup(CHROM, TGT - 1, TGT, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != TGT - 1:
        continue
    from_alt, from_ref = 0, 0
    comp = defaultdict(list)
    for pu in col.pileups:
        aln = pu.alignment
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        if pu.is_del or pu.is_refskip or pu.query_position is None or not aln.query_sequence:
            continue
        b = aln.query_sequence[pu.query_position]
        tag = "ALT" if (aln.query_name, aln.is_reverse) in alt_names else "ref"
        comp[b].append(tag)
        if b == "C" and aln.query_sequence[pu.query_position] == b:
            if tag == "ALT":
                from_alt += 1
        if tag == "ref" and b == "C":
            pass
    n = sum(len(v) for v in comp.values())
    for b, tags in sorted(comp.items()):
        c = tags.count("ALT")
        print(f"  base {b}: {len(tags)} reads ({c} from ALT-reads, {len(tags)-c} from ref-reads)")
    print(f"  total {n}")

# fragment identity among alt reads: query_name + mate info
print("\nALT-read identities:")
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    rows = {}
    for pu in col.pileups:
        aln = pu.alignment
        if aln.query_name not in {n for n, r in alt_names}:
            continue
        if pu.is_del or pu.is_refskip or pu.query_position is None or not aln.query_sequence:
            continue
        if aln.query_sequence[pu.query_position] != "A":
            continue
        rows[id(aln)] = aln
    names = defaultdict(list)
    for aln in list(rows.values()):
        names[aln.query_name].append(aln)
    frags = 0
    for qn, alns in names.items():
        for aln in alns:
            mate_s = aln.next_reference_start if aln.next_reference_start is not None else "?"
            print(f"  {qn} strand={'+' if not aln.is_reverse else '-'} start={aln.reference_start} "
                  f"mate_start={mate_s} template_len={aln.template_length} read1={aln.is_read1}")
        frags += 1  # one query_name line group
    print(f"distinct query_names among alt reads: {len(names)}")
bam.close()