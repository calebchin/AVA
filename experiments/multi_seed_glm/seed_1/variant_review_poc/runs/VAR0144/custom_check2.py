"""Corrected: for tumor alt reads, where are the extra mismatches besides the variant itself?"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr8", 112776482
POS0 = POS - 1
bt = bam_access.open_tumor()
extra = []
for r in bt.fetch(CHROM, POS0 - 130, POS0 + 131):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    seq = r.query_sequence
    if seq is None:
        continue
    qpos = r.get_reference_positions()
    if POS0 not in set(qpos):
        continue
    i0 = None
    for i, rp in enumerate(qpos):
        if rp == POS0:
            i0 = i
    if i0 is None or seq[i0].upper() != "C":
        continue
    extra.append((r.query_name, r.get_tag("NM") if r.has_tag("NM") else None))
print("alt read names + NM:", extra)
# Proper mismatch localization needs the reference base; use read MD tag if present for NM=2 reads
bt = bam_access.open_tumor()
for r in bt.fetch(CHROM, POS0 - 130, POS0 + 131):
    if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
        continue
    seq = r.query_sequence
    qpos = r.get_reference_positions()
    if POS0 not in set(qpos):
        continue
    i0 = None
    for i, rp in enumerate(qpos):
        if rp == POS0:
            i0 = i
    if i0 is None or seq[i0].upper() != "C":
        continue
    md = r.get_tag("MD") if r.has_tag("MD") else None
    print(r.query_name, "NM=", r.get_tag("NM") if r.has_tag("NM") else None, "MD=", md, "start=", r.reference_start)