#!/usr/bin/env python
"""QA check: raw stored base letters by strand at the locus (verifies pileup base convention)."""
import json, os, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr3", 67167174
POS0 = POS - 1

for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    counts = {}
    rows = []
    for al in bam.fetch(CHROM, POS0, POS + 1):
        if al.is_supplementary or al.is_secondary or al.is_duplicate or al.is_qcfail:
            continue
        pairs = dict((r, q) for q, r in al.get_aligned_pairs(matches_only=True))
        if POS0 not in pairs:
            continue
        qpos = pairs[POS0]
        base_raw = al.query_sequence[qpos].upper()
        base_fwd = base_raw if not al.is_reverse else {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}[base_raw]
        key = (base_fwd, "+" if not al.is_reverse else "-")
        counts[key] = counts.get(key, 0) + 1
        if base_fwd == "A":
            bq = al.query_qualities[qpos] if al.query_qualities is not None else None
            rows.append(dict(read=al.query_name, strand="-" if al.is_reverse else "+", raw=base_raw,
                             fwd=base_fwd, bq=bq, nm=al.get_tag("NM") if al.has_tag("NM") else None, start=al.reference_start))
    bam.close()
    print(sample, json.dumps({f"{k[0]}_{k[1]}": v for k, v in sorted(counts.items())}))
    if sample == "tumor":
        print(json.dumps(rows))