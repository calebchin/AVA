#!/usr/bin/env python
"""Supplementary context view for VAR0192 (my copy; not the shared script).

Window pileup at chr2:115833229 +/- 7 bp in tumor and normal:
per-position base counts + alt-A count by strand, and per-read NM for REF reads
at the locus (mismatch burden on non-alt reads). Read-only via bam_access.
"""
import os, sys, json
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr2", 115833229
POS0 = POS1 - 1
FLANK = 7

def window(sample_name, opener):
    bam = opener()
    out = {}
    # 1) per-position base counts in window
    cols = {}
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                counts.setdefault("indel/skip", 0)
                counts["indel/skip"] += 1
                continue
            b = aln.query_sequence[q].upper()
            counts[b] = counts.get(b, 0) + 1
        cols[p] = counts
    out["window_counts"] = {POS0 + 1 + off: cols.get(POS0 + off, {}) for off in range(-FLANK, FLANK + 1)}
    # 2) alt-A reads at locus: strand split and position-in-read, plus REF-read NM distribution
    nm_ref, nm_alt, alt_strand_pos = [], [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            if b == "A":
                alt_strand_pos.append(("fwd" if not aln.is_reverse else "rev", q, aln.infer_query_length()))
                if nm is not None: nm_alt.append(nm)
            else:
                if nm is not None: nm_ref.append(nm)
    from collections import Counter
    out["alt_reads_strand_qpos"] = alt_strand_pos
    out["nm_dist_ref_reads"] = dict(sorted(Counter(nm_ref).items())) if nm_ref else {}
    out["nm_dist_alt_reads"] = dict(sorted(Counter(nm_alt).items())) if nm_alt else {}
    out["n_ref_reads_nm"] = len(nm_ref)
    bam.close()
    return out

res = {
    "tumor": window("tumor", bam_access.open_tumor),
    "normal": window("normal", bam_access.open_normal),
}
print(json.dumps(res, indent=1))