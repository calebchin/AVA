#!/usr/bin/env python
"""VAR0276 custom read-level check: exact placement of the alt base within reads."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, ALT, REF = "chr4", 79326548, "T", "A"

def inspect(fh, name):
    print(f"=== {name} ===")
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        pos_zero = POS - 1
        offset_in_read = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == pos_zero:
                offset_in_read = qp  # 0-based index of the variant base within the read
                break
        if offset_in_read is None:
            continue
        base = r.query_sequence[offset_in_read]
        bq = r.query_qualities[offset_in_read]
        rlen = r.query_length
        d_from_start = offset_in_read
        d_to_end = rlen - 1 - offset_in_read
        print(f"{name} alt-read sample={getattr(r, 'sample', '?')} flag={r.flag} strand={'+' if not r.is_reverse else '-'} "
              f"read_len={rlen} baseObs={base} BQ={bq} MAPQ={r.mapping_quality} NM={r.get_tag('NM') if r.has_tag('NM') else 'NA'} "
              f"idxInRead={offset_in_read} distFromStart={d_from_start} distToEnd={d_to_end} start={r.reference_start}")
    # ref reads near-end burden for context
    end1 = end5 = 0
    nref = 0
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        off = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == pos_zero:
                off = qp
                break
        if off is None:
            continue
        if r.query_sequence[off] == REF:
            nref += 1
            d = min(off, r.query_length - 1 - off)
            if d < 1:
                end1 += 1
            if d < 5:
                end5 += 1
    print(f"{name}: ref reads={nref} refDist<1bp={end1} refDist<5bp={end5}")

inspect(open_tumor(), "TUMOR")
inspect(open_normal(), "NORMAL")