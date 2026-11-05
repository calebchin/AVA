#!/usr/bin/env python3
"""Custom derived features for VAR0219 chr14:28467332 A>G.

Copied idea from shared extract_pileup_features.py but computes EXTRA views:
  - per-read mismatch positions for all reads overlapping the locus (to see if
    alt-supporting reads look globally bad vs the background)
  - background error rate at the site (per-base pileup incl. low-BQ reads)
  - homopolymer / sequence context around the locus
  - mate/overlap info for alt reads (same-fragment collapse check)
"""
import sys, json, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
from pysam import AlignmentFile  # noqa

CHROM, POS, REF, ALT = "chr14", 28467332, "A", "G"

def get_ref_seq():
    # reference base + context from the reads' MD / reference start offsets
    return None

for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    out = {"sample": sample}
    bf = opener()
    read_detail = []
    for al in bf.fetch(CHROM, POS - 1, POS):
        if al.is_unmapped or al.is_duplicate or al.is_secondary or al.is_supplementary:
            continue
        if al.reference_start > POS - 1 or (al.reference_end or 0) <= POS - 1:
            continue  # read must span the position
        qpos = None
        for pair in al.get_aligned_pairs(matches_only=True):
            if pair[1] == POS - 1:
                qpos = pair[0]
                break
        if qpos is None:
            read_detail.append({"name": al.query_name, "flag": al.flag,
                                "start": al.reference_start + 1, "end": al.reference_end,
                                "base": None, "note": "no aligned base (del/skip)"})
            continue
        base = al.query_sequence[qpos]
        bqval = al.query_qualities[qpos]
        nm = al.get_tag("NM") if al.has_tag("NM") else None
        md = al.get_tag("MD") if al.has_tag("MD") else None
        nm_far = al.get_tag("XQ") if al.has_tag("XQ") else None
        read_detail.append(
            {
                "name": al.query_name,
                "flag": al.flag,
                "start": al.reference_start + 1,
                "end": al.reference_end,
                "strand": "-" if al.is_reverse else "+",
                "bq": bqval,
                "mapq": al.mapping_quality,
                "base": base,
                "nm": nm,
                "md": (md[:60] if isinstance(md, str) else md),
                "mate_start": al.next_reference_start + 1,
                "insert": al.template_length,
                "len": al.query_length,
                "dist_to_end": min(POS - al.reference_start,
                                   al.reference_end - POS) - 1 if al.reference_end else None,
            }
        )
    counts = {}
    for r in read_detail:
        counts[r.get("base")] = counts.get(r.get("base"), 0) + 1
    out["depth"] = len(read_detail)
    out["counts"] = counts
    out["nonref_reads"] = [r for r in read_detail if r.get("base") not in (REF, None)]
    out["read_detail"] = read_detail
    print(json.dumps(out, indent=1))
    bf.close()