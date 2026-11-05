"""Verify the extra T-reads: cigars, deletion/insertion spanning POS, base via cigar walk."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

POS = 46701462
tumor, normal = open_tumor(), open_normal()

def walk(read, pos0):
    """Return (base, bq) aligned at 0-based ref pos0 via cigar walk; also deletion/insertion status."""
    ref = read.reference_start
    qi = 0
    for op, ln in read.cigartuples or []:
        # op: 0 M,1 I,2 D,3 N,4 S,5 H,6 P,7 =,8 X
        if op in (0, 7, 8):
            if ref <= pos0 < ref + ln:
                return read.query_sequence[qi + (pos0 - ref)], read.query_qualities[qi + (pos0 - ref)], "M"
            ref += ln; qi += ln
        elif op in (1, 4):
            qi += ln
        elif op in (2, 3):
            if ref <= pos0 < ref + ln:
                return None, None, "D/N"
            ref += ln
    return None, None, "off"

for name, bam in (("tumor", tumor), ("normal", normal)):
    print(f"== {name} ==")
    for read in bam.fetch("chr4", POS, POS + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        rpos_list = read.get_reference_positions()
        idx = None
        for i, rpos in enumerate(rpos_list):
            if rpos == POS:
                idx = i; break
        raw = None
        if idx is not None:
            raw = read.query_sequence[idx]
        base, bq, mode = walk(read, POS)
        same = (raw == base) if (raw is not None and base is not None) else "n/a"
        print(f"qname={read.query_name} start={read.reference_start} cigar={read.cigarstring} "
              f"qlen={len(read.query_sequence)} rposlen={len(rpos_list)} NM={read.get_tag('NM') if read.has_tag('NM') else None} "
              f"raw_base={raw} raw_bq={read.query_qualities[idx] if idx is not None else None} "
              f"walk_base={base} walk_bq={bq} walk_mode={mode} rawEQwalk={same} rev={read.is_reverse}")