#!/usr/bin/env python
"""VAR0193 extra context: reference sequence +/-20bp, per-base strand support,
and mismatch-context of alt reads in the tumor. Read-only; uses bam_access."""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CH, POS = "chr10", 105325197  # 1-based
P0 = POS - 1

def ctx():
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        counts = {}
        for col in bam.pileup(CH, P0 - 20, P0 + 20, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0,
                              ignore_overlaps=False):
            c = Counter()
            for pr in col.pileups:
                a = pr.alignment
                if a.is_duplicate or a.is_secondary or a.is_supplementary:
                    continue
                qp = pr.query_position
                if qp is None or a.query_sequence is None:
                    c["del"] += 1
                    continue
                c[a.query_sequence[qp].upper()] += 1
            counts[col.reference_pos + 1] = dict(c)
        # reference base = consensus across window
        window = "".join(max(counts.get(p, {}), key=lambda b: counts.get(p, {}).get(b, 0)) if counts.get(p) else "N"
                         for p in range(POS - 20, POS + 21))
        alt = counts.get(POS, {})
        return window, alt

def alt_read_detail():
    bam = bam_access.open_tumor()
    rows = []
    for col in bam.pileup(CH, P0, P0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlapping_pairs=False):
        if col.reference_pos != P0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if pr.query_position is None:
                continue
            if a.query_sequence[pr.query_position].upper() != "G":
                continue
            # mismatches vs reference across the read
            nm = a.get_tag("NM") if a.has_tag("NM") else None
            rows.append(dict(name=a.query_name, strand="-" if a.is_reverse else "+",
                             read_len=a.query_length or len(a.query_sequence or ""),
                             qpos=pr.query_position, nm=nm,
                             start=a.reference_start + 1, end=a.reference_end))
    return rows

def main():
    # alt support per strand per read is in evidence.json; here do window + alt detail
    bam = bam_access.open_tumor()
    counts = {}
    for col in bam.pileup(CH, P0 - 20, P0 + 20, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        c = Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            qp = pr.query_position
            if qp is None:
                c["-"] += 1
            else:
                c[a.query_sequence[qp].upper()] += 1
        counts[col.reference_pos + 1] = c
    seq = ""
    for p in range(POS - 20, POS + 21):
        c = counts.get(p, Counter())
        seq += c.most_common(1)[0][0] if c else "N"
    print("window[-20:+20] tumor-consensus:", seq)
    print("pos_of_variant_in_window:    ", " " * 20 + seq[20] +
          f"  (window base == requested ref 'A'? {seq[20] == 'A'})")
    print("per-base counts pos-5..pos+5:")
    for p in range(POS - 5, POS + 6):
        print("  ", p, dict(counts.get(p, {})))
    print("\nTUMOR alt (G) reads, overlap-check:")
    for r in alt_read_detail():
        print("  ", r)

if __name__ == "__main__":
    main()