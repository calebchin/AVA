"""Custom context view for VAR0325 (chr18:136334 G>A).
Window check: per-read sequence around the locus in tumor & normal,
per-read mismatches anywhere in the aligned read, mate (first/second),
and indel/CIGAR context. Read-only; uses shared bam_access.
"""
import sys, os, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, W = "chr18", 136334, 15  # window half-width in bp
START, END = POS - 1 - W, POS - 1 + W  # 0-based

def sample_brief(sam, label):
    print("="*20, label, "="*20)
    stats = collections.Counter()
    mism_by_read = {}
    for r in sam.fetch(CHROM, START, END):
        if r.is_unmapped:
            continue
        stats["total"] += 1
        if r.is_secondary: stats["secondary"] += 1; continue
        if r.is_supplementary: stats["supplementary"] += 1; continue
        if r.is_duplicate: stats["dup"] += 1
        key = ("R1" if r.is_read1 else "R2" if r.is_read2 else "uni")
        stats[key] += 1
        # position of pos within read
        seqpos = r.get_reference_positions(full_length=True)
        idx = seqpos.index(POS-1) if seqpos and (POS-1) in seqpos else None
        base = r.query_sequence[idx] if idx is not None else "-"
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        mism_by_read.setdefault((r.query_name, key), []).append((key, r.is_reverse, r.reference_start, idx, base, nm, r.query_length))
    for k, v in sorted(mism_by_read.items()):
        for entry in v:
            print(k[0][:50], entry)
    print(dict(stats))

for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    sample_brief(opener(), label)