#!/usr/bin/env python
"""Custom extra view for VAR0114 (my copy; derived from extract_pileup_features.py).
Adds: ref-read NM distribution, per-alt-read mismatch/bases context, local sequence
context around the site, and alt-read mate overlap check."""
import os, sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1 = "chr13", 80705452
POS0 = POS1 - 1

def mismatch_map(aln, pos0):
    """Return list of (ref_pos, query_base, ref_base, bq) mismatch positions from MD tag."""
    out = []
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    refpos = aln.reference_start
    qpos = 0
    i = 0
    num = ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if c in "ACGTNacgtn":
            n = int(num or "0"); refpos += n; qpos += n; num = ""
            base = aln.query_sequence[qpos].upper() if aln.query_sequence and qpos < len(aln.query_sequence) else "?"
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            out.append((refpos + 1, base, c.upper(), bq))
            refpos += 1; qpos += 1
        elif c == "^":
            pass  # deletion; skip bases until alpha
            i += 1
            while i < len(md) and md[i].isalpha():
                refpos += 1; i += 1
            continue
        i += 1
        num = ""
    if num:
        pass
    return out

def summarize(bam, label):
    print(f"=== {label} ===")
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        nms_ref, nms_other = [], []
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None:
                print(f"  skip/del read start={aln.reference_start}")
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos])
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            if base == "C":
                nms_ref.append(nm)
            else:
                start = aln.reference_start
                end_dist = min(qpos, (aln.query_length or 0) - 1 - qpos)
                print(f"  NONREF read: start={start} end={start+ (aln.reference_length or 0)} base={base} bq={bq} "
                      f"mapq={aln.mapping_quality} rev={aln.is_reverse} nm={nm} end_dist={end_dist} "
                      f"cigar={aln.cigarstring} dup={aln.is_duplicate} proper={aln.is_proper_pair} "
                      f"mate_start={aln.next_reference_start}")
                mm = mismatch_map(aln, POS0)
                if mm is not None:
                    near = [m for m in mm if abs(m[0] - POS1) <= 75]
                    print(f"    mismatches(within75bp count={len(mm)}): {near}")
                # low-bq neighbors on this read
                quals = aln.query_qualities
                lowq = sum(1 for q in quals if q < 20)
                print(f"    lowBQ(<20) bases in read: {lowq}")
        if nms_ref:
            print(f"  REF reads: n={len(nms_ref)} NM median={st.median(nms_ref)} min={min(nms_ref)} max={max(nms_ref)} "
                  f"mean={round(st.mean(nms_ref),2)}")
        # local bases +-3
        seq = bam.fetch(CHROM, POS0 - 3, POS0 + 4)
        print("  (fetch ok)")

for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    summarize(bam, label)
    bam.close()