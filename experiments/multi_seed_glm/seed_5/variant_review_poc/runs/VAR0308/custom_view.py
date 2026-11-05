#!/usr/bin/env python -I
"""VAR0308 custom read-level checks v2 (my own copy; derived from the shared extractor's
approach). Fixes v1's bug: pysam get_aligned_pairs returns (query_pos, ref_pos).

Extra features computed here:
  - NM of REF (G) reads vs ALT (C) reads at the locus, tumor and normal
    (is NM>=1 on alt reads just the variant itself, or region-wide mismatch?)
  - indel (I/D CIGAR ops) within +/-10 bp of the locus per read
  - per-read extra mismatches across a +/-30 bp window vs majority consensus
    -> paralog / clustered-mismatch check
  - alt fragment redundancy: distinct (start, mate-start) pairs
  - ref-base identity at the column (should be G per reference)
"""
import json
import statistics as st
import sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr1", 147757950
POS0 = POS1 - 1


def base_at(aln, pos0):
    """(base, bq, qpos) of aln at reference pos0 via manual CIGAR walk, else None."""
    rp = aln.reference_start
    q = 0
    if aln.cigartuples is None or aln.query_sequence is None:
        return None
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):
            if rp <= pos0 < rp + ln:
                qpos = q + (pos0 - rp)
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
                return aln.query_sequence[qpos].upper(), bq, qpos
            rp += ln
            q += ln
        elif op in (1, 4):
            q += ln
        elif op in (2, 3):
            if rp <= pos0 < rp + ln and op == 3:
                return None
            rp += ln
    return None


def indel_near(aln, pos0, half=10):
    """Total length of I/D CIGAR ops within +/-half bp of pos0."""
    if aln.cigartuples is None:
        return 0
    rp = aln.reference_start
    count = 0
    for op, ln in aln.cigartuples:
        if op == 1:                      # insertion placed at ref_pos
            if abs(rp - pos0) <= half:
                count += ln
        elif op in (2, 3):
            if rp <= pos0 + half and rp + ln - 1 >= pos0 - half:
                count += ln
            rp += ln
        elif op in (0, 7, 8):
            rp += ln
    return count


def profile(bam, label, majority):
    primary = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos == POS0:
            for p in col.pileups:
                primary.append(p.alignment)
    site = [(a, base_at(a, POS0)) for a in primary]
    ref_reads = [a for a, b in site if b and b[0] == "G"]
    alt_reads = [a for a, b in site if b and b[0] == "C"]
    other = Counter(b[0] for a, b in site if b and b[0] not in "GC")

    def nm_of(rs):
        return [a.get_tag("NM") for a in rs if a.has_tag("NM")]

    win_lo, win_hi = POS0 - 30, POS0 + 30
    alt_mm = []
    for a in alt_reads:
        rp = a.reference_start
        q = 0
        mm = 0
        for op, ln in a.cigartuples or []:
            if op in (0, 7, 8):
                for i in range(ln):
                    r = rp + i
                    if win_lo <= r <= win_hi:
                        b = a.query_sequence[q + i].upper()
                        maj = majority.get(r)
                        if maj and b != maj:
                            mm += 1
                rp += ln
                q += ln
            elif op in (1, 4):
                q += ln
            elif op in (2, 3):
                rp += ln
        alt_mm.append(mm)
    ref_mm = []
    for a in ref_reads:
        rp = a.reference_start
        q = 0
        mm = 0
        for op, ln in a.cigartuples or []:
            if op in (0, 7, 8):
                for i in range(ln):
                    r = rp + i
                    if win_lo <= r <= win_hi:
                        b = a.query_sequence[q + i].upper()
                        maj = majority.get(r)
                        if maj and b != maj:
                            mm += 1
                rp += ln
                q += ln
            elif op in (1, 4):
                q += ln
            elif op in (2, 3):
                rp += ln
        ref_mm.append(mm)

    frag = Counter((a.reference_start, a.next_reference_start) for a in alt_reads)
    rqbq = [b[1] for a, b in site if b and b[0] == "G"]
    return {
        "label": label,
        "depth_primary": len(primary),
        "G_count": len(ref_reads),
        "C_count": len(alt_reads),
        "other_bases": dict(other),
        "ref_NM_counts": dict(Counter(nm_of(ref_reads))),
        "alt_NM_counts": dict(Counter(nm_of(alt_reads))),
        "indel_near_reads_all": sum(1 for a in primary if indel_near(a, POS0) > 0),
        "indel_near_total_len_all": sum(indel_near(a, POS0) for a in primary),
        "alt_reads_with_indel_near": sum(1 for a in alt_reads if indel_near(a, POS0) > 0),
        "window_majority_mismatch_alt_reads": {
            "median": st.median(alt_mm) if alt_mm else None,
            "max": max(alt_mm) if alt_mm else None,
            "n_leq1": sum(1 for x in alt_mm if x <= 1),
        },
        "window_majority_mismatch_ref_reads": {
            "median": st.median(ref_mm) if ref_mm else None,
            "max": max(ref_mm) if ref_mm else None,
        },
        "alt_distinct_start_mate_pairs": len(frag),
        "alt_reads_in_groups_ge2": sum(c for c in frag.values() if c >= 2),
        "ref_bq_median": st.median(rqbq) if rqbq else None,
    }


out = {}
with bam_access.open_tumor() as tb:
    majority = {}
    for rp in range(POS0 - 30, POS0 + 31):
        c = Counter()
        for pr in tb.pileup(CHROM, rp, rp + 1, truncate=True, stepper="nofilter",
                            max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
            if pr.reference_pos != rp:
                continue
            for p in pr.pileups:
                if p.query_position is not None and p.alignment.query_sequence is not None:
                    c[p.alignment.query_sequence[p.query_position].upper()] += 1
        majority[rp] = c.most_common(1)[0][0] if c else None
        tb.reset() if False else None
out["context_majority_plus_minus30bp"] = {str(k): v for k, v in sorted(majority.items())}

with bam_access.open_tumor() as tb:
    out["tumor_custom"] = profile(tb, "tumor", majority)
with bam_access.open_normal() as nb:
    out["normal_custom"] = profile(nb, "normal", majority)

dst = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0308/custom_view.json"
with open(dst, "w") as f:
    json.dump(out, f, indent=1, default=str)
print(json.dumps(out, indent=1, default=str))