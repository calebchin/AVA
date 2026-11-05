#!/usr/bin/env python
"""Custom deep-dive for VAR0162 (modified copy logic, separate script)."""
import sys, os, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr8", 83388879 - 1, "C", "T"
W = 30  # window

def fmt_cigar(a):
    return a.cigarstring

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

def window_mismatch_profile(bam, tag):
    print(f"===== {tag} window {CHROM}:{POS0-W+1}-{POS0+W} =====")
    # per-column summary (must process within the loop)
    collected = {}
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        counts = {}
        indel = 0
        for pr in col.pileups:
            aln = pr.alignment
            b = None
            qpos = pr.query_position
            if qpos is not None and aln.query_sequence is not None:
                b = aln.query_sequence[qpos].upper()
            counts[b] = counts.get(b, 0) + 1
            try:
                if pr.indel in (-1, 1, -2, 2):
                    indel += 1
            except Exception:
                pass
        s = "".join(f"{b}:{n} " for b, n in sorted(counts.items(), key=lambda x: -x[1]) if b)
        print(f"  pos {col.reference_pos+1}: depth={col.n}  {s} indelreads={indel}")

def alt_read_detail(bam, tag):
    print(f"===== {tag} ALT READ DETAIL =====")
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            if base != ALT:
                continue
            bq = aln.query_qualities[qpos] if aln.query_qualities is not None else None
            # mismatch positions relative to read within window
            mm = []
            for pil in aln.get_aligned_pairs():
                rp, qp = pil
                if rp is None or qp is None:
                    continue
                if POS0 - W <= rp <= POS0 + W and aln.query_sequence:
                    rb = aln.query_sequence[qp].upper()
                    # unknown reference; flag anything that's not C at POS0 and count reads' mismatches via NM only
                    pass
            mq = aln.mapping_quality
            name = aln.query_name
            mate_ref = aln.next_reference_start
            is_rev = aln.is_reverse
            cig = fmt_cigar(aln)
            start = aln.reference_start
            end = aln.reference_end
            print(f"  {name} base={base} bq={bq} mq={mq} rev={is_rev} start={start} end={end} "
                  f"mateStart={mate_ref} cigar={cig} NM={aln.get_tag('NM') if aln.has_tag('NM') else None}")

window_mismatch_profile(bt, "TUMOR")
window_mismatch_profile(bn, "NORMAL")
print()
alt_read_detail(bt, "TUMOR")

# BQ distribution at the locus among REF reads and low-BQ ref reads
print("===== TUMOR locus BQ by base =====")
for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    from collections import Counter
    qb = {}
    for pr in col.pileups:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        b = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else -1
        qb.setdefault(b, []).append(bq)
    for b, qs in sorted(qb.items()):
        print(f"  base {b}: n={len(qs)} median={st.median(qs)} distribution={Counter(qs)}")
bt.close(); bn.close()