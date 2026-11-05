#!/usr/bin/env python
"""VAR0150 derived read-level views (my copy only):
1. per-alt-read collateral mismatch positions (besides the variant base itself)
2. neighborhood pileup +/-40bp: any non-ref base at other positions (hotspot check)
3. the two reads sharing ref_start=79135416: same fragment (overlap) or duplicates?
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0150")
import bam_access

CHROM, POS, REF, ALT = "chr2", 79135461, "C", "A"  # POS 1-based
pos0 = POS - 1

out = {"sample_notes": "tumor_focus", "alt_read_mismatches": [], "neighborhood": []}

bt = bam_access.open_tumor()
# --- 1. alt reads in a window: collect their mismatch positions vs reference
lo, hi = pos0 - 10, pos0 + 10
for col in bt.pileup(CHROM, lo, hi + 1, truncate=False, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if pr.query_position is None or aln.query_sequence is None:
            continue
        if col.reference_pos != pos0:
            continue
        base = aln.query_sequence[pr.query_position].upper()
        if base != ALT:
            continue
        # gather all mismatch positions on this read
        mism = []
        refseq = aln.get_reference_sequence() if hasattr(aln, "get_reference_sequence") else None
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if qp is None or rp is None:
                continue
            qb = aln.query_sequence[qp].upper()
            if rp == pos0:
                continue
            # reference base: use pileup-free approach via get_reference_sequence
            if refseq is not None and rp - aln.reference_start < len(refseq):
                rb = refseq[rp - aln.reference_start].upper()
            else:
                rb = None
            if rb is not None and qb != rb:
                mism.append(abs(rp - pos0) if rp > pos0 else -(pos0 - rp))
        out["alt_read_mismatches"].append(
            dict(ref_start=int(aln.reference_start), collat_offsets=mism,
                 n_collat=len(mism), nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None))

# --- 2. neighborhood: per-position non-ref base counts within +/-40bp
import collections
for p in range(pos0 - 40, pos0 + 41):
    counts = collections.Counter()
    depth = 0
    for col in bt.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            depth += 1
            counts[aln.query_sequence[pr.query_position].upper()] += 1
    refb = counts.most_common(1)[0][0] if counts else None
    nonref = sum(c for b, c in counts.items() if b != refb) if refb else 0
    tag = "*" if p == pos0 else ""
    if p == pos0 or nonref > 0:
        out["neighborhood"].append(dict(pos=p + 1, depth=depth, counts=dict(counts),
                                        dominant=refb, nonref=nonref, site=tag))
bt.close()
bn = bam_access.open_normal()
norm = collections.Counter()
for col in bn.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != pos0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        if pr.query_position is not None and aln.query_sequence is not None:
            norm[aln.query_sequence[pr.query_position].upper()] += 1
bn.close()
out["normal_site_counts"] = dict(norm)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "derived_features.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))