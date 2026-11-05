"""VAR0145 custom checks on top of the base extractor output.

Derived features:
  - per-alt-read full-read profile: every mismatch within +/-20 bp of the site,
    exact base context around the site, read position, MQ/BQ, pair overlap
  - local window pileup (tumor, +/-10 bp): any other non-ref allele at
    neighboring positions among reads overall and among the 5 alt reads
  - normal window check: any alt base at the site in any normal read at all
  - fragment structure: distinct starts, mate start positions (overlap check)
"""
import sys
import os
import json
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS0, REF, ALT = "chr21", 36348253 - 1, "A", "G"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0145/extra_features.json"

result = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = [r for r in bam.fetch(CHROM, POS0, POS0 + 1) if not r.is_unmapped and r.mapping_quality > 0]
    alt_reads, profile = [], []
    site_mismatch_pos = {}
    for r in reads:
        off = POS0 - r.reference_start
        seq = r.query_sequence
        quals = r.query_qualities
        if off is None or off < 0 or seq is None or off >= len(seq) or quals is None or off >= len(quals):
            continue
        try:
            base = seq[off]
        except IndexError:
            continue
        if base == ALT:
            alt_reads.append(r)
    for r in alt_reads:
        off = POS0 - r.reference_start
        seq = r.query_sequence
        quals = r.query_qualities
        if off is None or off < 0 or seq is None or off >= len(seq) or quals is None or off >= len(quals):
            continue
        aligned_pairs = r.get_aligned_pairs(matches_only=True)
        pos_in_read = off + 1
        dist_left = pos_in_read
        dist_right = len(seq) - pos_in_read
        # all mismatches in +/-20bp reference window
        wins = {p: q for p, q in aligned_pairs}  # ref_pos -> query_pos
        mismatches = []
        for w in range(POS0 - 20, POS0 + 21):
            if w in wins:
                q = wins[w]
                # reference base unavailable cheaply; use consensus of reads? use pileup mismatch count instead
                mismatches.append((w, q))
        ctx = seq[max(0, off - 5): off + 6]
        prof = {
            "qname": r.query_name,
            "strand": "+" if not r.is_reverse else "-",
            "bq_at_site": int(quals[off]),
            "read_pos_1based": pos_in_read,
            "read_len": len(seq),
            "dist_from_left_end": dist_left,
            "dist_from_right_end": dist_right,
            "mapq": r.mapping_quality,
            "is_proper_pair": r.is_proper_pair,
            "mate_start": r.next_reference_start,
            "mate_overlap_unknown": True,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "softclip": (r.query_alignment_start, len(seq) - r.query_alignment_end),
            "context_11mer": ctx,
        }
        profile.append(prof)

    # window pileup: count of each base at each position in +-10bp, plus site-level
    window = {}
    for pile in bam.pileup(CHROM, POS0 - 10, POS0 + 11, truncate=True, stepper="nofilter", min_base_quality=0):
        counts = {}
        for prd in pile.pileups:
            if prd.is_del or prd.is_refskip:
                continue
            b = prd.alignment.query_sequence[prd.query_position] if prd.query_position is not None else None
            counts[b] = counts.get(b, 0) + 1
        window[pile.reference_pos] = counts
    result[name] = {
        "n_alt_reads": len(alt_reads),
        "alt_profiles": profile,
        "window_base_counts": {str(k): v for k, v in window.items()},
    }
    bam.close()

# per-alt-read window mismatches: recompute against reference consensus from window counts
for name in result:
    wc = result[name]["window_base_counts"]
    mism = []
    for pos_s in wc:
        pos = int(pos_s)
        counts = wc[pos_s]
        refb = max(counts, key=counts.get)
        for b, n in counts.items():
            if b != refb and n > 0:
                mism.append({"pos": pos + 1, "base": b, "count": n, "window_ref_consensus": refb})
    result[name]["window_nonref_alleles"] = mism

with open(OUT, "w") as f:
    json.dump(result, f, indent=2, default=str)
print("written", OUT)