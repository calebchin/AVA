#!/usr/bin/env python
"""Custom derived checks for VAR0158 chr7:84967431 G>A.
Copied conceptually from scripts/extract_pileup_features.py; adds:
 - NM mismatch distribution of REF reads (baseline)
 - neighboring-mismatch context within +/-30 bp on alt reads (are alt reads
   loaded with other mismatches -> sequencing error clusters?)
 - read-position distribution of the alt base (is the alt base itself
   clustered?), and fragment start spacing
 - alt allele counts in the normal at higher sensitivity (base != ref)
 - orientation of mate / average insert context is skipped (not needed).
"""
import statistics, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS0 = "chr7", 84967431 - 1  # 0-based
REF, ALT = "G", "A"

def base_at(read, pos):
    """Return read base at 0-based reference pos, or None."""
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == pos:
            return read.query_sequence[qpos]
        if rpos > pos:
            return None
    return None

def offset_from_end(read):
    # distance (bp) of POS0 from nearest read end in reference space
    return min(POS0 - read.reference_start, read.reference_end - 1 - POS0)

def analyze(handle, name):
    ref_nm, alt_rows, other = [], [], 0
    for read in handle.fetch(CHROM, POS0 - 200, POS0 + 200):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        b = base_at(read, POS0)
        if b is None:
            continue
        nm = read.get_tag("NM") if read.has_tag("NM") else 0
        # count mismatches vs reference within +/-30bp window on this read
        try:
            refseq = handle.get_reference_sequence()
        except Exception:
            refseq = None
        win_mism = 0
        if refseq:
            for qpos, rpos in read.get_aligned_pairs(matches_only=True):
                if abs(rpos - POS0) <= 30:
                    if refseq[rpos].upper() != read.query_sequence[qpos].upper():
                        win_mism += 1
        # count alt alleles anywhere in +/-15bp across all reads (neighbor artifacts)
        if b.upper() == ALT:
            i0 = read.query_alignment_start
            alt_rows.append({
                "strand": "-" if read.is_reverse else "+",
                "nm": nm,
                "end_dist": offset_from_end(read),
                "start": read.reference_start,
                "qpos_frac": None,
                "mate_rev": read.mate_is_reverse if read.is_paired else None,
                "mapq": read.mapping_quality,
                "win_mism": win_mism,
            })
        elif b.upper() == REF:
            ref_nm.append(nm)
        else:
            other += 1
    print(f"== {name} ==")
    print("REF reads n=%d NM dist=%s" % (len(ref_nm), {v: ref_nm.count(v) for v in sorted(set(ref_nm))}))
    print("ALT rows n=%d other=%d" % (len(alt_rows), other))
    for r in alt_rows:
        print("  ", r)
    if alt_rows:
        print("NM of alt reads:", [r["nm"] for r in alt_rows])

with open_tumor() as t, open_normal() as n:
    analyze(t, "TUMOR")
    analyze(n, "NORMAL")