#!/usr/bin/env python
"""Custom read-level view for VAR0019 chr22:23941275 G>T.
Based on the shared extractor's machinery (bam_access helper), extended with:
 - mate mapping info (mate chrom/MQ/coord) for every read at the locus
 - mismatch positions (from MD tag) and base identity context around the locus
 - per-read pileup row +/-/other around locus in both samples
"""
import sys, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # pysam AlignmentFile handles

CHROM, POS, REF, ALT = "chr22", 23941275, "G", "T"
POS0 = POS - 1  # 0-based

def md_read_info(read, pos0):
    """Return (mismatch_positions_relative_to_pos0, list of (offset, read_base)) via MD tag."""
    md = None
    for tag, val in read.get_tags():
        if tag == "MD":
            md = val
            break
    mism = []
    if md is None:
        return None
    # parse MD: numbers, letters (mismatch), ^deletions
    ref_off = 0
    i = 0
    import re
    tokens = re.findall(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])", md)
    # easier manual parse
    s = md
    idx = 0
    refpos = read.reference_start
    out = []
    n = ""
    while idx < len(s):
        c = s[idx]
        if c.isdigit():
            n += c
        else:
            refpos += int(n) if n else 0
            n = ""
            if c == "^":
                # deletion: consume letters
                idx += 1
                while idx < len(s) and s[idx].isalpha():
                    refpos += 1
                    idx += 1
                continue
            elif c.isalpha():
                out.append(refpos)  # 0-based ref pos of mismatch
                refpos += 1
        idx += 1
        if n and idx == len(s):
            refpos += int(n)
    return out

def analyze(handle, label):
    print("=" * 70)
    print(label)
    reads = list(handle.fetch(CHROM, POS0, POS0 + 1))
    # pileup row
    counts = collections.Counter()
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        b = None
        for qpos, rpos in r.get_aligned_pairs():
            if rpos == POS0:
                b = r.query_sequence[qpos]
                break
        if b is None:
            counts["del/skip"] += 1
        else:
            counts[b.upper()] += 1
    print("  pileup (primary non-dup):", dict(counts))

    for r in reads:
        if r.is_secondary or r.is_supplementary:
            print(f"  [secondary/supp] {r.query_name} flag={r.flag}")
            continue
        b = "?"
        for qpos, rpos in r.get_aligned_pairs():
            if rpos == POS0:
                if qpos is None:
                    b = "DEL/SKIP"
                else:
                    b = r.query_sequence[qpos]
                break
        mate = "-"
        try:
            if r.mate_is_unmapped:
                mate = "mate_unmapped"
            else:
                mate = f"mate={r.next_reference_name}:{r.next_reference_start+1} mq{r.mapping_quality}"
        except Exception as e:
            mate = "mate_err"
        md = dict(r.get_tags()).get("MD", "noMD")
        info = md_read_info(r, POS0)
        d_from_site = [p - POS0 for p in info] if info is not None else []
        bq = None
        for qpos, rpos in r.get_aligned_pairs():
            if rpos == POS0 and qpos is not None:
                bq = r.query_qualities[qpos]
                break
        print(f"  {r.query_name[:18]:18s} flag={r.flag:5d} base={str(b):8s} bq={str(bq):4s} "
              f"mq={r.mapping_quality:3d} start={r.reference_start+1} len={r.query_length:3d} "
              f"nm={dict(r.get_tags()).get('NM','?')} {mate} md={md} "
              f"mismatch_off_vs_site={sorted(d_from_site)}")

for h, lab in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    try:
        analyze(h, lab)
    finally:
        h.close()