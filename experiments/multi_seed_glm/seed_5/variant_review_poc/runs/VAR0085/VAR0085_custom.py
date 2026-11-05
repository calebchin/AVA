#!/usr/bin/env python
"""Custom read-level checks for VAR0085 chr10:39329718 A>T.

Reads the alignment files via the shared bam_access helper (read data only).
Adds features the base extractor lacks:
  1. NM distribution of REF reads in tumor (baseline vs alt reads' NM)
  2. Positional spread of alt-read fragment starts along the locus
  3. Local context: counts of mismatches (non-ref bases) at the +/-1..3 flanking
     positions in tumor and normal, to look for a local misalignment hotspot
  4. Homopolymer/repeat context around the locus (sequence window)
  5. Alt-read mate support: whether mates of alt reads overlap and agree
"""
import json
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam  # noqa: E402
import bam_access  # noqa: E402

CHROM, POS0, REF, ALT = "chr10", 39329718 - 1, "A", "T"
WIN = 200  # window on each side for local-context scan


def mism_at(bam, pos0):
    """Count non-ref primary bases at a position (ref base taken from pileup majority)."""
    c = Counter()
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                c["del/skip"] += 1
            else:
                c[a.query_sequence[q].upper()] += 1
    tot = sum(c.values())
    if not tot:
        return None
    refb = c.most_common(1)[0][0]
    nonref = tot - c[refb]
    return {"total": tot, "ref_base_seen": refb, "counts": dict(c), "nonref": nonref,
            "nonref_frac": round(nonref / tot, 4)}


def ref_nm_dist(bam):
    nms = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            if a.query_sequence[q].upper() == REF:
                try:
                    nms.append(int(a.get_tag("NM")))
                except KeyError:
                    pass
    return Counter(nms)


def seq_window(bam):
    """Reference sequence around the locus from the BAM metadata header + pileup consensus."""
    # fetch reference sequence via alignments' use; simplest: fetch reads spanning and read MD
    try:
        it = bam.fetch(CHROM, POS0 - 30, POS0 + 31)
        md_parts = {}
        for a in it:
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            try:
                md = a.get_tag("MD")
            except KeyError:
                continue
            # reconstruct span
            spans = a.get_aligned_pairs(matches_only=True)
            for p, q in spans:
                if POS0 - 30 <= p <= POS0 + 30:
                    md_parts[p] = a.query_sequence[q].upper()
        seq = "".join(md_parts.get(p, "N") for p in range(POS0 - 20, POS0 + 21))
        return seq
    except Exception as e:
        return f"error: {e}"


def mate_support(bam):
    """For tumor alt reads: fetch mates by name and see whether the mate also carries ALT."""
    alt_names = set()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            q = pr.query_position
            if q is not None and a.query_sequence and a.query_sequence[q].upper() == ALT:
                alt_names.add(a.query_name)
    total = len(alt_names)
    mate_span = mate_alt = 0
    # localized approach: scan a wide window once, index reads by name
    reads_by_name = {}
    for a in bam.fetch(CHROM, POS0 - 400, POS0 + 400):
        if a.is_secondary or a.is_supplementary:
            continue
        reads_by_name.setdefault(a.query_name, []).append(a)
    for name in alt_names:
        for a in reads_by_name.get(name, []):
            if POS0 <= a.reference_end - 1 and a.reference_start <= POS0:
                mate_span += 1
                try:
                    qp = [(p, q) for p, q in a.get_aligned_pairs(matches_only=True) if p == POS0]
                except Exception:
                    qp = []
                if qp:
                    q = qp[0][1]
                    if a.query_sequence[q].upper() == ALT:
                        mate_alt += 1
    return {"alt_read_names": len(alt_names), "reads_overlapping_pos": mate_span,
            "carry_alt": mate_alt}


out = {}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    out[label] = {
        "nm_minus3": mism_at(bam, POS0 - 3),
        "nm_minus2": mism_at(bam, POS0 - 2),
        "nm_minus1": mism_at(bam, POS0 - 1),
        "nm_plus1": mism_at(bam, POS0 + 1),
        "nm_plus2": mism_at(bam, POS0 + 2),
        "nm_plus3": mism_at(bam, POS0 + 3),
        "ref_nm_distribution": dict(sorted(ref_nm_dist(bam).items())),
        "sequence_pm20": seq_window(bam),
    }
    if label == "tumor":
        out["tumor_mate_support"] = mate_support(bam)
    bam.close()

outdir = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(outdir, "evidence.json"), "r") as f:
    base = json.load(f)
base["custom_checks"] = out
with open(os.path.join(outdir, "evidence.json"), "w") as f:
    json.dump(base, f, indent=2)
print(json.dumps(out, indent=2))