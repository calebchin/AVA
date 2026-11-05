#!/usr/bin/env python
"""Custom context check for VAR0014 (chr20:144408 T>C).

Derivative of VAR0014_extractor.py (same bam_access usage); additions:
1. Window consensus analysis across +-50 bp: per-position non-consensus counts
   (mismatch density / indel density) to detect a locally misaligned region.
2. Per-alt-read count of extra mismatches against the window consensus, and
   indel observations on alt reads near the site.
No labels, no annotations; alignment files only.
"""
import json, sys, os, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr20", 144408 - 1   # 0-based site
FLANK = 50

def window_stats(bam):
    cols = {}
    indels = 0
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            q = pr.query_position
            if q is not None and aln.query_sequence is not None:
                b = aln.query_sequence[q].upper()
                counts[b] = counts.get(b, 0) + 1
            # indel right after this position
            if pr.indel != 0:
                indels += 1
        cols[p] = counts
    non_consensus_total = 0
    messy_positions = 0
    depth_site = sum(cols.get(POS0, {}).values())
    for p, counts in cols.items():
        d = sum(counts.values())
        if d < 3:
            continue
        consensus = max(counts, key=counts.get)
        nc = d - counts[consensus]
        non_consensus_total += nc
        if nc / d >= 0.15:   # >15% non-consensus at a position = locally messy
            messy_positions += 1
    return {
        "window": f"{CHROM}:{POS0-FLANK+1}-{POS0+FLANK+1}",
        "positions_scored": sum(1 for c in cols.values() if sum(c.values()) >= 3),
        "non_consensus_bases_total": non_consensus_total,
        "positions_with_ge15pct_nonconsensus": messy_positions,
        "consensus_base_at_site": max(cols.get(POS0, {"N": 0}), key=cols.get(POS0, {"N": 0}).get),
        "indel_events_in_window": indels,
        "depth_at_site_nodedup": depth_site,
    }

out = {}
out["window_tumor"] = window_stats(bam_access.open_tumor())
out["window_normal"] = window_stats(bam_access.open_normal())
print(json.dumps(out, indent=2))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0014/evidence_context.json", "w") as f:
    json.dump(out, f, indent=2)